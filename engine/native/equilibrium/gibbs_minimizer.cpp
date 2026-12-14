#include "equilibrium/gibbs_minimizer_nlp.hpp"
#include "equilibrium/ipopt.hpp"
#include "equilibrium/action_detail.hpp"
#include "equilibrium/phase_addition.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "contributions/helmholtz.hpp"

#include "core/trace.hpp"

#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/x87_precision.hpp"

#include <IpIpoptData.hpp>
#include <IpLibraryLoader.hpp>
#include <IpLinearSolvers.h>

#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <exception>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>

// Instantiated once in equilibrium/singular_value_decompositions.cpp.
extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;
extern template class Eigen::JacobiSVD<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>;

namespace epcsaft::equilibrium {
namespace {
constexpr double bound_infinity = 1.0e19;
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
}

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
struct Curvature final {
    double minimum = 0.0, equilibrated = 1.0, band = 0.0, magnitude = 0.0;
    Eigen::VectorXd scale;
};

Curvature reduced_curvature_at(const CompiledSystem& compiled, const PhasePoint& at, const std::vector<double>& multipliers,
    std::vector<double>& jacobian, const Eigen::VectorXd* frozen = nullptr) {
    const bool isochoric = compiled.isochoric_cell();
    const bool entropy_maximum = isochoric && compiled.problem.internal_energy_j;
    if ((compiled.feasibility_cell() && !isochoric) || at.point.empty()) return {};
    if (jacobian.empty()) jacobian = compiled.jacobian_at(at);
    auto prepared = at;
    prepared.point.resize(compiled.primal_size);
    using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const auto width = static_cast<Eigen::Index>(prepared.point.size());
    const auto n = width - isochoric;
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
    const Eigen::MatrixXd objective = Eigen::Map<const Dense>((entropy_maximum ? compiled.entropy_hessian_at(prepared, &entropy_magnitude) : compiled.hessian_at(prepared, {}, isochoric)).data(), width, width).topLeftCorner(n, n);
    Eigen::MatrixXd weighted = Eigen::MatrixXd::Zero(n, n);
    if (!entropy_maximum) weighted = Eigen::Map<const Dense>(
        compiled.constraint_hessian_at(prepared, multipliers, isochoric).data(), width, width).topLeftCorner(n, n);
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
    Eigen::VectorXd d = frozen ? *frozen : magnitude.diagonal().unaryExpr([](double s) { return s > 0.0 ? 1.0 / std::sqrt(s) : 1.0; }).eval();
    const Eigen::MatrixXd scaled = d.asDiagonal() * hessian * d.asDiagonal();
    const auto [equilibrated, kappa] = reduce(scaled, constraints * d.asDiagonal());
    const double dsd = (d.asDiagonal() * magnitude * d.asDiagonal()).norm(), rounding = static_cast<double>(n) * dsd;
    return {reduce(hessian, constraints).first, equilibrated,
            std::numeric_limits<double>::epsilon() * (rounding + 2.0 * kappa * scaled.norm()), dsd, std::move(d)};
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
    if (compiled.has_ions || compiled.has_reaction || (!compiled.flash_pair && !compiled.isochoric_cell() && (phases.size() != 2 || phases[0].kind == phases[1].kind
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

bool valid_previous_phase(const EquilibriumResult& start, std::size_t p, std::size_t n) {
    if (!start.success || p >= start.phase_count || start.mole_fractions.size() != start.phase_count * n
        || start.molar_densities.size() != start.phase_count
        || !(std::isfinite(start.molar_densities[p]) && start.molar_densities[p] > 0)) return false;
    const auto first = start.mole_fractions.begin() + p * n;
    return std::all_of(first, first + n, [](double x) { return std::isfinite(x) && x >= 0; });
}

std::vector<double> start_point(const CompiledSystem& c, const EquilibriumResult& start, std::vector<double> point) {
    if (start.phase_count != c.shape.size()) return point;
    const auto n = c.component_count();
    const bool prescribed = c.problem.prescribed_liquid_composition.has_value();
    c.pin_liquid_composition(point);
    const double t = prescribed ? c.seed_temperature() : start.temperature.value_or(c.seed_temperature());
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        if (!valid_previous_phase(start, p, n)) continue;
        const auto& phase = c.problem.phases[p];
        const auto& layout = c.shape[p];
        const auto first = start.mole_fractions.begin() + p * n;
        const auto x = prescribed && p == 0 ? *c.problem.prescribed_liquid_composition : std::vector<double>(first, first + n);
        if (!prescribed || p != 0)
            for (std::size_t j = 0; j < layout.x.size(); ++j) point[layout.x[j]] = std::log(x[phase.support[j]]);
        if (layout.amount && start.amounts.size() == c.shape.size() && std::isfinite(start.amounts[p]) && start.amounts[p] > 0)
            point[*layout.amount] = start.amounts[p];
        double density = start.molar_densities[p];
        if (!prescribed && phase.is_pinned() && start.temperature && start.pressure)
            density = solve_density(*c.model, t, *start.pressure, x, branch_of(phase.kind), std::nullopt).molar_density;
        const double coefficient = c.model->parameters().ideal_gas ? 1 : c.model->packing_fraction_coefficient(t, x);
        point[layout.volume] = std::log(coefficient * density);
    }
    auto i = c.primal_size - c.free_intensive_count;
    if (c.problem.temperature.free && start.temperature) point[i++] = *start.temperature;
    if (c.problem.pressure.free && start.pressure) point[i] = *start.pressure;
    if (c.feasibility_cell() && start.multipliers.size() == c.rank + c.charge_row_count)
        std::copy(start.multipliers.begin(), start.multipliers.end(), point.begin() + c.primal_size);
    return point;
}

bool usable_start(const CompiledSystem& c, const EquilibriumResult& start) {
    const bool prescribed = c.problem.prescribed_liquid_composition.has_value();
    if (start.phase_count != c.shape.size()) return false;
    if (prescribed) {
        if (!start.has_state() || !start.belongs_to(*c.model) || !start.declaration || !start.declaration->prescribed_liquid_composition
            || start.declaration->phases.size() != c.shape.size() || !std::isfinite(*start.pressure) || *start.pressure <= 0
            || !all_numeric(start.multipliers)) return false;
    } else if (!supports_split_seed(c) || start.amounts.size() != c.shape.size()) {
        return false;
    }
    const auto n = c.component_count();
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        if (!valid_previous_phase(start, p, n)) return false;
        const auto first = start.mole_fractions.begin() + p * n;
        if (prescribed) {
            const auto& support = c.problem.phases[p].support;
            if (start.declaration->phases[p].support != support
                || !std::all_of(support.begin(), support.end(), [&](auto i) { return first[i] > 0; })) return false;
        } else {
            if (!(std::isfinite(start.amounts[p]) && start.amounts[p] > 0)
                || !std::all_of(first, first + n, [](double x) { return x > 0; })) return false;
            const double coefficient = c.model->packing_fraction_coefficient(start.temperature.value_or(c.seed_temperature()), {first, first + n});
            if (!admitted_packing_fraction(coefficient * start.molar_densities[p])) return false;
        }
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
    result.phase_pressure_closures.clear();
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
    result.coordinates.clear();
    result.solid_amounts.clear();
    result.solid_affinity_decades.clear();
}

void refuse(EquilibriumResult& result, Candidate as) {
    result.candidate = as;
    result.success = false;
    result.failure = nullptr;
    // Refinement republishes the same feasibility rows with their original duals.
    result.constraint_multipliers.clear();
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
    if (compiled_.ideal) return false;
    if (!(cap > 0.0)) return false;
    if (state.identity != compiled_.optimizer_identity() || state.basis != compiled_.B
        || !declaration_difference(state.declaration, optimizer_declaration(compiled_.problem)).empty()) {
        if (scope_) scope_->probe("warm_ineligible", {}, 0, "layout changed");
        return false;
    }
    const auto n = chart_.size(), m = constraint_rows_.size();
    if (state.point.size() != n || state.lower.size() != n || state.upper.size() != n || state.lambda.size() != m)
        return false;
    auto chart = chart_;
    auto start = predicted ? std::vector<double>(start_.begin(), start_.begin() + n) : state.point;
    if (!predicted && !compiled_.feasibility_cell()) for (auto i : amount_columns_)
        chart[i] = std::max(start[i], policy::PHASE_DISAPPEARANCE_AMOUNT.value * compiled_.feed_total);
    std::vector<double> lower(n), upper(n), gl(m), gu(m);
    if (!get_bounds_info(n, lower.data(), upper.data(), m, gl.data(), gu.data())) return false;
    const double a = 1.0 / compiled_.feed_total, push = policy::EQUILIBRIUM_WARM_PUSH.value;
    warm_lower_.assign(n, 0.0); warm_upper_.assign(n, 0.0); warm_lambda_.resize(m);
    for (std::size_t j = 0; j < m; ++j) {
        warm_lambda_[j] = state.lambda[j] / a;
        if (!std::isfinite(warm_lambda_[j]) || std::abs(state.lambda[j]) > cap) return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        double y = start[i] / chart[i];
        const bool lo = lower[i] > -bound_infinity, hi = upper[i] < bound_infinity;
        const double width = hi && lo ? upper[i] - lower[i] : INFINITY;
        if (!(width > 0.0)) return false;
        if (lo) y = std::max(y, lower[i] + std::min(push * std::max(1.0, std::abs(lower[i])), push * width));
        if (hi) y = std::min(y, upper[i] - std::min(push * std::max(1.0, std::abs(upper[i])), push * width));
        if (!std::isfinite(y) || (lo && !(y > lower[i])) || (hi && !(y < upper[i]))) return false;
        const double unit = std::find(amount_columns_.begin(), amount_columns_.end(), i) != amount_columns_.end() ? compiled_.feed_total : 1.0;
        for (int side = 0; side < 2; ++side) {
            if (!(side == 0 ? lo : hi)) continue;
            const double slack = side == 0 ? y - lower[i] : upper[i] - y;
            double z = (side == 0 ? state.lower[i] : state.upper[i]) * chart[i] / unit;
            if (!(z >= 0.0) || !std::isfinite(z)) return false;
            z = std::max(z, push);
            const double product = z * slack;
            if (!std::isfinite(product) || z > cap) return false;
            (side == 0 ? warm_lower_[i] : warm_upper_[i]) = z / a;
        }
        start[i] = y * chart[i];
    }
    std::copy(start.begin(), start.end(), start_.begin());
    chart_ = std::move(chart);
    warm_ = true;
    return true;
}

GibbsMinimizer::GibbsMinimizer(
    const CompiledSystem& compiled, std::vector<double> start, core::Scope* scope, const DriverLimits* limits,
    bool physical_amounts, std::optional<std::pair<std::size_t, double>> log_packing_lower_bound, SpinodalWorkspace* spinodal
)
    : compiled_(compiled), spinodal_(spinodal), start_(std::move(start)), scope_(scope), limits_(limits), log_packing_lower_bound_(log_packing_lower_bound) {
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
    const auto box = composition_box(compiled_);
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
            const auto scan = spinodal_search(compiled_, limits_, NAN, nullptr, nullptr, spinodal_);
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
    if (base_.empty()) return true;
    bool admitted = true;
    for (auto i : amount_columns_) {
        if (x[i] == base_[i]) continue;
        if (!std::isfinite(lower_[i])) {
            step_rule_error_ = "phase amount lower slack unavailable for a changed amount";
            return false;
        }
        if (base_[i] > lower_[i] && x[i] - lower_[i] < policy::EQUILIBRIUM_AMOUNT_STEP_RETENTION.value * (base_[i] - lower_[i]))
            admitted = false;
    }
    return admitted;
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
    if (!x) throw std::invalid_argument("Ipopt callback requires a point");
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
        if (callback.diagnostics_on()) callback.probe("row_values", values);
        const auto& rows = constraint_rows_;
        for (Ipopt::Index row = 0; row < m; ++row) g[row] = values[rows[row]];
        return true;
    });
}

bool GibbsMinimizer::eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool,
    Ipopt::Index m, Ipopt::Index entries, Ipopt::Index* row, Ipopt::Index* column, Ipopt::Number* values) {
    if (entries != m * n) return false;
    if (!values) {
        for (Ipopt::Index i = 0; i < entries; ++i) {
            row[i] = i / n;
            column[i] = i % n;
        }
        return true;
    }
    return evaluate_callback(x, "eval_jac_g", [&] {
        const bool constraints = !core::CalculationWork::active_limit() && !compiled_.feasibility_cell()
            && !compiled_.problem.envelope && !compiled_.problem.azeotrope;
        const auto jacobian = compiled_.jacobian_at(prepared(n, x, !constraints), constraints);
        for (auto r : constraint_rows_)
            for (Ipopt::Index j = 0; j < n; ++j) *values++ = jacobian[r * n + j] * chart_[j];
        return true;
    });
}

bool GibbsMinimizer::eval_h(Ipopt::Index n, const Ipopt::Number* x, bool,
    Ipopt::Number objective, Ipopt::Index m, const Ipopt::Number* lambda, bool,
    Ipopt::Index entries, Ipopt::Index* row, Ipopt::Index* column, Ipopt::Number* values) {
    core::Scope scope("ipopt_eval_h");
    if (entries != n * (n + 1) / 2 || (limits_ && !limits_->spend(limits_->hessian_calls, limits_->hessian_cap))) return false;
    ++hessian_calls_;
    if (!values) {
        for (Ipopt::Index i = 0; i < n; ++i)
            for (Ipopt::Index j = 0; j <= i; ++j) {
                *row++ = i;
                *column++ = j;
            }
        return true;
    }
    return evaluate_callback(x, "eval_h", [&] {
        const auto& at = prepared(n, x, true);
        if (!objective_hessian_ && (!compiled_.feasibility_cell() || compiled_.ideal || scope.on()
            || core::CalculationWork::active_limit())) objective_hessian_ = compiled_.hessian_at(at, {});
        if (!constraint_hessian_ || !std::equal(lambda, lambda + m, constraint_hessian_multipliers_.begin(),
                constraint_hessian_multipliers_.end())) {
            constraint_hessian_.reset();
            constraint_hessian_multipliers_.assign(lambda, lambda + m);
            constraint_hessian_ = compiled_.constraint_hessian_at(at, constraint_hessian_multipliers_);
        }
        for (Ipopt::Index i = 0; i < n; ++i)
            for (Ipopt::Index j = 0; j <= i; ++j) {
                const auto k = static_cast<std::size_t>(i) * n + j;
                const auto f = objective_hessian_ ? (*objective_hessian_)[k] : 0.0;
                *values++ = (objective * f + (*constraint_hessian_)[k]) * chart_[i] * chart_[j];
            }
        return true;
    });
}

bool GibbsMinimizer::intermediate_callback(
    Ipopt::AlgorithmMode mode, Ipopt::Index iter, Ipopt::Number obj_value,
    Ipopt::Number inf_pr, Ipopt::Number inf_du, Ipopt::Number mu,
    Ipopt::Number d_norm, Ipopt::Number regularization_size,
    Ipopt::Number alpha_du, Ipopt::Number alpha_pr, Ipopt::Index ls_trials,
    const Ipopt::IpoptData* ip_data, Ipopt::IpoptCalculatedQuantities* ip_cq
) {
    if (scope_) {
        scope_->probe("ipopt_iteration", obj_value, iter);
        const auto& diagnostics = observations_.ipopt_diagnostics;
        if (scope_->diagnostics_on() && (!diagnostics || !diagnostics->last || diagnostics->last->mode != int(mode))) {
            const auto current = ip_data->curr();
            const double dimension = current->x()->Dim() + current->s()->Dim() + current->y_c()->Dim() + current->y_d()->Dim();
            scope_->probe("ipopt_augmented_dimension", dimension, iter);
        }
    }
    if (observations_.ipopt_diagnostics)
        observe_ipopt(*observations_.ipopt_diagnostics, nullptr, {int(mode), iter, ls_trials, obj_value, inf_pr, inf_du,
            mu, d_norm, regularization_size, alpha_du, alpha_pr});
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
    if (status != Ipopt::SUCCESS && observations_.ipopt_diagnostics && std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE")) {
        IpoptPoint point;
        point.tnlp_coordinates.assign(x, x + n);
        point.tnlp_lower_multipliers.assign(z_L, z_L + n);
        point.tnlp_upper_multipliers.assign(z_U, z_U + n);
        point.tnlp_constraint_multipliers.assign(lambda, lambda + m);
        point.coordinate_scale = chart_;
        point.constraint_rows = constraint_rows_;
        point.declaration = std::make_shared<const EquilibriumProblem>(compiled_.problem);
        point.rows = compiled_.rows;
        point.objective_factor = 1.0 / compiled_.feed_total;
        observations_.ipopt_diagnostics->failed_point = std::move(point);
    }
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
    result.convergence.residual = NAN;
    if (compiled.problem.prescribed_liquid_composition) result.objective = NAN;
    result.rows = compiled.rows;
    result.reference_diagnostics = compiled.reference_diagnostics;
    result.phase_count = compiled.problem.phases.size();
    result.unknown_count = compiled.unknown_count();
    result.jacobian_rank = compiled.jacobian_rank;
    result.last_rank = compiled.last_rank;
    result.generic_nullity = compiled.generic_nullity;
    if (!compiled.feasible) {
        // Structural rank loss at the generic point: no start, no optimizer, no candidate.
        result.solver_status = "NOT_RUN";
        result.message = "rank-deficient declared equations; nonlinear solve not run";
        result.convergence.stop = compiled.flash_pair ? core::Stop::singular : core::Stop::infeasible;
        if (compiled.flash_pair) {
            result.convergence.cause = "flash_pair_rank";
            for (const auto& row : compiled.rows)
                if (caloric_row(row.kind) || row.kind == RowKind::Volume)
                    result.message += std::string("; ") + row_kind_name(row.kind);
        }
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

namespace {
struct IpoptBackend final {
    std::string_view name;
    IpoptLinearSolver flag;
    std::initializer_list<const char*> symbols{};
};

// Required dynamic entry points in Ipopt 3.14.20's double-precision interfaces.
constexpr IpoptBackend ipopt_backends[] = {
    {"dense", 0}, {"mumps", IPOPTLINEARSOLVER_MUMPS},
    {"ma27", IPOPTLINEARSOLVER_MA27, {"ma27ad", "ma27bd", "ma27cd", "ma27id"}},
    {"ma57", IPOPTLINEARSOLVER_MA57, {"ma57ad", "ma57bd", "ma57cd", "ma57ed", "ma57id"}},
    {"ma77", IPOPTLINEARSOLVER_MA77, {"ma77_open_d", "ma77_default_control_d", "ma77_open_nelt_d",
        "ma77_input_vars_d", "ma77_input_reals_d", "ma77_analyse_d", "ma77_factor_d", "ma77_factor_solve_d",
        "ma77_solve_d", "ma77_resid_d", "ma77_scale_d", "ma77_enquire_posdef_d", "ma77_enquire_indef_d",
        "ma77_alter_d", "ma77_restart_d", "ma77_finalise_d", "mc68_default_control_i", "mc68_order_i"}},
    {"ma86", IPOPTLINEARSOLVER_MA86, {"ma86_analyse_d", "ma86_default_control_d", "ma86_factor_d",
        "ma86_factor_solve_d", "ma86_solve_d", "ma86_finalise_d", "mc68_default_control_i", "mc68_order_i"}},
    {"ma97", IPOPTLINEARSOLVER_MA97, {"ma97_analyse_d", "ma97_default_control_d", "ma97_factor_d",
        "ma97_factor_solve_d", "ma97_solve_d", "ma97_finalise_d", "ma97_free_akeep_d"}},
    {"pardiso", IPOPTLINEARSOLVER_PARDISO, {"pardisoinit", "pardiso", "pardiso_ipopt_newinterface"}},
    {"pardisomkl", IPOPTLINEARSOLVER_PARDISOMKL}, {"spral", IPOPTLINEARSOLVER_SPRAL}, {"wsmp", IPOPTLINEARSOLVER_WSMP},
};

std::string probe_ipopt_library(const std::string& path, std::initializer_list<const char*> symbols, bool mc19 = false) {
    // Ipopt releases its handle after a solve, while OpenMP worker threads can outlive it.
    static auto& libraries = *new std::map<std::string, std::unique_ptr<Ipopt::LibraryLoader>>;
    static std::mutex mutex;
    const std::lock_guard lock(mutex);
    const auto loaded = libraries.find(path);
    auto fresh = loaded == libraries.end() ? std::make_unique<Ipopt::LibraryLoader>(path) : nullptr;
    auto& loader = fresh ? *fresh : *loaded->second;
    try {
        for (const auto* symbol : symbols) loader.loadSymbol(symbol);
        if (mc19) loader.loadSymbol("mc19ad");
    } catch (const Ipopt::DYNAMIC_LIBRARY_FAILURE& error) {
        return error.Message();
    }
    if (fresh) libraries.emplace(path, std::move(fresh));
    return {};
}
} // namespace

std::string select_ipopt_linear_solver(Ipopt::OptionsList* options, std::optional<std::size_t> augmented_bound) {
    const char* forced = std::getenv("EPCSAFT_IPOPT_LINEAR_SOLVER");
    std::string name;
    const bool from_file = options && options->GetStringValue("linear_solver", name, "");
    if (!from_file) name = forced ? forced : "";
    // An options file can exercise Ipopt's own rejection of an unsupplied custom solver.
    if (from_file && name == "custom") return name;
    const bool automatic = name.empty();
    if (automatic) {
        if (augmented_bound && *augmented_bound <= policy::EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION) return "dense";
        name = "ma57";
    }
    const auto* backend = std::find_if(std::begin(ipopt_backends), std::end(ipopt_backends),
        [&](const auto& candidate) { return name == candidate.name; });
    if (backend == std::end(ipopt_backends)) {
        std::string admitted;
        for (const auto& candidate : ipopt_backends) admitted += (admitted.empty() ? "" : ", ") + std::string(candidate.name);
        throw std::invalid_argument("EPCSAFT_IPOPT_LINEAR_SOLVER must be one of " + admitted + "; got " + name);
    }
    if (!backend->flag) return name;
    const auto linked = IpoptGetAvailableLinearSolvers(1);
    const auto available = IpoptGetAvailableLinearSolvers(0);
    const bool hsl = backend->flag & IPOPTLINEARSOLVER_ALLHSL;
    const bool pardiso = backend->flag == IPOPTLINEARSOLVER_PARDISO;
    if (!hsl && !pardiso) {
        if (linked & backend->flag) return name;
        throw std::invalid_argument("Ipopt linear solver '" + name + "' is not linked into this Ipopt build");
    }

    const char* option = hsl ? "hsllib" : "pardisolib";
    const char* variable = hsl ? "EPCSAFT_HSL_LIBRARY" : "EPCSAFT_PARDISO_LIBRARY";
    const char* configured = std::getenv(variable);
    std::string path = hsl ? "libhsl." IPOPT_SHAREDLIBEXT : "libpardiso." IPOPT_SHAREDLIBEXT;
    const bool option_registered = !hsl || ((available ^ linked) & IPOPTLINEARSOLVER_ALLHSL);
    const bool from_option = option_registered && options && options->GetStringValue(option, path, "");
    bool set_option = false;
    if (option_registered && !from_option && configured && *configured) {
        path = configured;
        set_option = true;
    }
    // Make explicit relative paths absolute without collapsing symlinks or canonicalizing away
    // $ORIGIN-relative symlinks, so the pinned cache and Ipopt track cwd while preserving RPATHs.
    const std::filesystem::path raw_path(path);
    if (raw_path.has_parent_path() && raw_path.is_relative()) {
        std::error_code ec;
        const auto resolved = std::filesystem::absolute(raw_path, ec);
        if (!ec) {
            path = resolved.string();
            if (option_registered && (from_option || set_option)) set_option = true;
        }
    }
    if (set_option && options && !options->SetStringValue(option, path))
        throw std::invalid_argument(std::string("Ipopt option rejected: ") + option);

    const bool load_solver = pardiso || !(linked & backend->flag);
    std::string scaling;
    const bool load_mc19 = hsl && !(linked & IPOPTLINEARSOLVER_MC19) && options
        && options->GetStringValue("linear_system_scaling", scaling, "") && scaling == "mc19";
    if (!load_solver && !load_mc19) return name;
    if (!(available & backend->flag)) {
        if (automatic) return "mumps";
        throw std::invalid_argument("Ipopt linear solver '" + name + "' cannot load '" + path + "': this Ipopt build has no loader for it");
    }
    if (automatic && !load_mc19) {
        // Keep the default MA57 availability check and its initial-path cache.
        static const std::pair<std::string, std::string> initial_probe{path, probe_ipopt_library(path, {"ma57ad"})};
        const auto error = path == initial_probe.first ? initial_probe.second : probe_ipopt_library(path, {"ma57ad"});
        return error.empty() ? "ma57" : "mumps";
    }
    const auto error = probe_ipopt_library(path, load_solver ? backend->symbols : std::initializer_list<const char*>{}, load_mc19);
    if (!error.empty())
        throw std::invalid_argument("Ipopt linear solver '" + name + "' cannot load '" + path + "': " + error);
    return name;
}

std::string linear_solver() {
    return select_ipopt_linear_solver(nullptr);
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
            + ": " + pair + distance + "; phases_coincide; a critical limit near these conditions is one possible, untested explanation";
    std::string at;
    if (!p.temperature.free) at += " at T = " + number(p.temperature.value) + " K";
    if (!p.pressure.free) at += (at.empty() ? " at P = " : ", P = ") + number(p.pressure.value) + " Pa";
    return pair + at + distance + "; phases_coincide; the declared split was rejected; Discover() searches other phase sets";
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


static EquilibriumResult admit_and_publish(const CompiledSystem& c, const PhasePoint& at,
    EquilibriumResult result, core::Scope& scope, const DriverLimits* limits, const TopologyCheck& topology) {
    const auto& full = at.point;
    const auto& amounts = topology.amounts;
    const auto& x = topology.compositions;
    const auto& problem = c.problem;
    const auto tolerance = problem.solver_options.value(policy::row);
    const auto reject = [&](std::string message, const char* cause, core::Stop stop = core::Stop::infeasible,
                            Candidate disposition = Candidate::Refused) {
        result.message = std::move(message);
        if (result.candidate == Candidate::Admitted) {
            result.convergence.stop = stop;
            result.convergence.cause = cause;
        }
        refuse(result, disposition);
        return std::move(result);
    };
    result.topology_event = topology.event;
    result.topology_phase = topology.phase;
    result.topology_pair = topology.pair;
    if (topology.phase && c.has_reaction && problem.phases[*topology.phase].kind == PhaseKind::Liquid) {
        const auto p = *topology.phase;
        if (reservoir_applicable(c, p)) result.vanished_composition = x[p];
        result.vanished_amount = amounts[p];
    }
    if (topology.event != TopologyEvent::None) {
        auto message = topology_sentence(c, topology);
        if (problem.prescribed_liquid_composition) message = "unresolved separation: " + message;
        return reject(std::move(message), topology.phase ? "phase_disappeared" : "phases_coalesced");
    }
    if (result.candidate != Candidate::Admitted) {
        refuse(result, result.candidate);
        return result;
    }
    if (limits && limits->expired()) {
        result.message = "elapsed work budget exhausted";
        reject_elapsed(result, scope, limits);
        return result;
    }
    bool present_solid = false;
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        if (solid_violates(c, at, s)) {
            result.solid_diagnostic_coordinates = full;
            return reject("solid classification violated after selection: " + problem.solids[s].name, "solid_classification");
        }
        present_solid |= c.solids[s].present;
    }
    if (present_solid || c.ideal || problem.prescribed_liquid_composition || c.flash_pair) {
        const auto info = inspect_sensitivity(c, full);
        result.last_rank = core::NumericalRank{"canonical", full.size(), info.rank, info.threshold};
        if (c.ideal) result.jacobian_rank = info.rank;
        if (!info.nonsingular) {
            if (!c.solids.empty()) result.solid_diagnostic_coordinates = full;
            std::string message = "rank-deficient classified equations";
            if (c.flash_pair)
                for (const auto& row : c.rows)
                    if (caloric_row(row.kind) || row.kind == RowKind::Volume)
                        message += std::string("; ") + row_kind_name(row.kind);
            return reject(std::move(message), c.flash_pair ? "flash_pair_rank" : "endpoint_rank", core::Stop::singular);
        }
    }
    std::vector<double> jacobian;
    const auto n = static_cast<Eigen::Index>(full.size());
    if (!c.log_charge_rows.empty() || !result.held_species.empty()) jacobian = c.jacobian_at(at);
    if (!result.held_species.empty() && !check_held_responses(c, [&]() -> Eigen::MatrixXd {
        return Eigen::Map<const RowMatrix>(jacobian.data(), c.rows.size(), n);
    }, coordinate_scale(c, at, n), result)) {
        refuse(result);
        return result;
    }
    if (!c.log_charge_rows.empty()) {
        const auto entries = c.numerical_rows(at, jacobian, full.size());
        const auto lu = Eigen::Map<const RowMatrix>(entries.data(), n, n).fullPivLu();
        result.last_rank = core::numerical_rank(lu, "log_charge");
        if (lu.rank() != n)
            return reject("rank-deficient log-charge equations", "log_charge_rank", core::Stop::singular);
    }
    Candidate disposition = Candidate::Refused;
    if (auto cause = local_phase_instability(c, at, disposition); !cause.empty())
        return reject(std::move(cause), "local_phase_instability", core::Stop::infeasible, disposition);

    const bool isochoric = c.isochoric_cell();
    std::vector<double> weights;
    if (!c.feasibility_cell() || isochoric) weights = constraint_weights(c, at, full, isochoric);
    if (!c.feasibility_cell()) result.constraint_multipliers = weights;
    const bool gibbs_manifold = c.flash_pair || (c.has_caloric_condition() && !isochoric);
    const bool split = gibbs_manifold && (c.flash_pair ? amounts.size() > c.rank : c.component_count() == 1 && amounts.size() == 2);
    if (split && (std::any_of(amounts.begin(), amounts.end(), [](double amount) { return !(amount > 0.0); })
        || (!c.flash_pair && at.volume[0] == at.volume[1])))
        return reject("caloric coexistence requires an interior distinct split", "caloric_split");
    if (!c.feasibility_cell() || isochoric || (gibbs_manifold && !split)) {
        const auto certify = [&](const PhasePoint& state, const Eigen::VectorXd* frozen) {
            std::vector<double> entries;
            if (!gibbs_manifold) return reduced_curvature_at(c, state,
                frozen ? constraint_weights(c, state, state.point, isochoric) : weights, frozen ? entries : jacobian, frozen);
            // Check Gibbs curvature at the endpoint with T and P fixed and the targets removed.
            auto fixed = problem;
            fixed.enthalpy_j.reset();
            fixed.entropy_j_per_k.reset();
            fixed.internal_energy_j.reset();
            fixed.volume_m3.reset();
            fixed.temperature = FreeValue::fixed(state.temperature);
            if (c.flash_pair) fixed.pressure = FreeValue::fixed(state.pressure);
            const auto tp = compile_problem(*c.model, fixed);
            auto point = tp.generic_point();
            for (std::size_t p = 0; p < tp.shape.size(); ++p) {
                for (std::size_t i = 0; i < tp.shape[p].x.size(); ++i) point[tp.shape[p].x[i]] = state.point[state.shape[p].x[i]];
                point[tp.shape[p].volume] = state.point[state.shape[p].volume];
                point[*tp.shape[p].amount] = state.amount[p];
            }
            point.resize(tp.primal_size);
            point = add_multipliers(tp, point, &result);
            const auto prepared = tp.prepare(point, false, &result.first_numerical_failure);
            return reduced_curvature_at(tp, prepared, constraint_weights(tp, prepared, point, true), entries, frozen);
        };
        const auto curvature = certify(at, nullptr);
        double margin = curvature.band;
        if (curvature.scale.size() && std::isfinite(curvature.equilibrated) && result.residuals.size() == full.size()) {
            if (jacobian.empty()) jacobian = c.jacobian_at(at);
            const auto entries = c.numerical_rows(at, jacobian, n);
            const auto rows = c.numerical_rows(at, result.residuals);
            const Eigen::Map<const RowMatrix> matrix(entries.data(), n, n);
            const Eigen::VectorXd delta = matrix.fullPivLu().solve(-Eigen::Map<const Eigen::VectorXd>(rows.data(), n));
            const auto primal = static_cast<Eigen::Index>(c.primal_size);
            const double step = delta.allFinite()
                ? delta.head(primal).cwiseQuotient(coordinate_scale(c, at, n).head(primal)).lpNorm<Eigen::Infinity>() : INFINITY;
            const auto moved = shifted_coordinates(full, delta, 1.0);
            double relative_weight_change = 0.0;
            if (!weights.empty() && !problem.internal_energy_j) {
                const auto shifted = constraint_weights(c, at, moved, isochoric);
                const double weight_norm = maximum_abs(weights);
                if (weight_norm > 0.0) relative_weight_change = largest_difference(weights, shifted) / weight_norm;
            }
            const double estimate = curvature.magnitude * (step + relative_weight_change);
            double change = NAN;
            if (!(std::abs(curvature.equilibrated) > margin + estimate)) {
                change = INFINITY;
                if (delta.allFinite()) try {
                    change = moved == full ? 0.0 : std::abs(curvature.equilibrated - certify(c.prepare(moved), &curvature.scale).equilibrated);
                } catch (const std::exception& error) {
                    rethrow_driver_defect(error);
                    core::retain_failure(result.first_numerical_failure, error, "reduced Hessian correction");
                }
                margin += std::isfinite(change) ? change : INFINITY;
            }
            scope.probe("reduced_hessian_correction", {change, estimate, step, std::isnan(change) ? 0.0 : 1.0});
        }
        result.reduced_hessian_minimum = curvature.minimum;
        scope.probe("reduced_hessian_equilibrated", curvature.equilibrated);
        scope.probe("reduced_hessian_band", curvature.band);
        if (!(curvature.equilibrated > margin)) {
            const bool negative = curvature.equilibrated < -margin;
            return reject(std::string("reduced_hessian_stability ") + (negative ? "is not positive definite" : "is indeterminate")
                + ": equilibrated minimum " + core::optional_number(curvature.equilibrated),
                "reduced_hessian_not_positive_definite", negative ? core::Stop::infeasible : core::Stop::singular,
                negative ? Candidate::Unstable : Candidate::Refused);
        }
    }
    if (const auto& prescribed = problem.prescribed_liquid_composition) {
        const auto& charge = c.model->parameters().charge_number;
        if (largest_difference(*prescribed, x[0]) > policy::COMPOSITION_SUM_TOLERANCE.value)
            return reject("prescribed liquid composition unresolved", "prescribed_liquid_composition");
        for (const auto& composition : x)
            if (std::abs(std::inner_product(composition.begin(), composition.end(), charge.begin(), 0.0))
                > policy::COMPOSITION_SUM_TOLERANCE.value)
                return reject("prescribed liquid state charge unresolved", "prescribed_liquid_charge");
    }
    if (!result.requested_tolerance_met.value_or(true))
        result.message += "; requested row tolerance " + core::optional_number(tolerance)
            + " not met by an available floor-limited state";
    result.temperature = at.temperature;
    result.pressure = at.pressure;
    if (!at.standard.reference_diagnostics.empty()) result.reference_diagnostics = at.standard.reference_diagnostics;
    if (!problem.prescribed_liquid_composition) result.amounts = amounts;
    for (std::size_t phase = 0; phase < x.size(); ++phase) {
        const auto& composition = x[phase];
        result.mole_fractions.insert(result.mole_fractions.end(), composition.begin(), composition.end());
        if (!c.model) continue;
        const double coefficient = c.model->packing_fraction_coefficient(at.temperature, composition);
        const double volume = c.model->parameters().ideal_gas ? at.volume[phase] / sum(at.composition[phase])
            : coefficient / std::exp(topology.log_packing[phase]);
        if (isochoric && problem.internal_energy_j) {
            const auto cv = c.model->state(at.temperature, 1.0 / volume, composition).caloric(epcsaft::PropertyObservable::TotalIsochoricHeatCapacity);
            if (!cv || !(*cv > 0.0)) throw std::domain_error("UV phase has no positive isochoric heat capacity");
        }
        result.molar_densities.push_back(1.0 / volume);
        result.packing_fractions.push_back(coefficient / volume);
    }
    result.multipliers.assign(full.begin() + c.primal_size, full.end());
    result.coordinates = full;
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        result.solid_amounts.push_back(c.solids[s].column ? full[*c.solids[s].column] : 0.0);
        const bool tied = s < result.tied_with.size() && !result.tied_with[s].empty();
        result.solid_affinity_decades.push_back(tied ? 0 : c.solid_affinity(at, s) / std::log(10.0));
    }
    if (x.size() == 2 && problem.phases[0].kind == PhaseKind::Liquid && problem.phases[1].kind == PhaseKind::Liquid
        && c.charge_row_count == 1) {
        const auto& charge = c.model->parameters().charge_number;
        for (std::size_t i = 0; i < charge.size(); ++i) if (charge[i] != 0 && x[0][i] > 0 && x[1][i] > 0) {
            const double phi = c.charge_row[0] ? result.multipliers[c.rank] : -result.multipliers[c.rank];
            result.electric_potential_difference_v = GAS_CONSTANT_J_PER_MOL_K * at.temperature / FARADAY_C_PER_MOL * phi;
            break;
        }
    }
    require_solution_shape(result, x.size(), c.component_count());
    if (limits) limits->check();
    result.prepared_endpoint = std::make_shared<const PhasePoint>(at);
    result.candidate = Candidate::Published;
    result.success = true;
    return result;
}

EquilibriumResult publish_candidate(const CompiledSystem& c, const PhasePoint& at,
    EquilibriumResult result, core::Scope& scope, const DriverLimits* limits) {
    return admit_and_publish(c, at, std::move(result), scope, limits, check_topology(c, at.point));
}

EquilibriumResult spinodal_search_failure(EquilibriumResult result, const std::string& cause, const SpinodalSearch& attempted) {
    refuse(result);
    result.message = cause; result.convergence.stop = core::Stop::left_domain;
    result.spinodal.emplace();
    result.spinodal->search = attempted;
    core::retain_failure(result.first_numerical_failure, cause, "spinodal search");
    return result;
}

static bool declared_pinned_vapor(const EquilibriumProblem& p) {
    return p.topology_declared && p.phase_calculation == PhaseCalculation::Declared && !p.temperature.free && p.pressure.free
        && std::any_of(p.phases.begin(), p.phases.end(), [](const auto& phase) {
            return phase.kind == PhaseKind::Vapor && phase.is_zero_pinned();
        });
}

Retry stalled_step_retry(const CompiledSystem& c, StartOrigin origin, Attempt kind, bool fatal,
    TopologyEvent topology, core::Stop stop) {
    const auto& p = c.problem;
    return origin == StartOrigin::PublicDeclaration && kind == Attempt::Cold && !fatal
        && topology == TopologyEvent::None && stop == core::Stop::stalled && c.has_reaction
        && p.topology_declared && p.phase_calculation == PhaseCalculation::Declared && !p.discovery
        && !p.solver_options.nested_solve && !c.feasibility_cell() && !p.temperature.free && !p.pressure.free
        && p.phases.size() == 2 && p.phases[0].is_free() && p.phases[1].is_free() && p.solids.empty()
        ? Retry::PhysicalAmounts : Retry::None;
}

Retry retry_after(Attempt kind, const CompiledSystem& c, bool non_error, bool fatal, Ipopt::SolverReturn status,
    TopologyEvent topology, core::Stop stop, Candidate candidate) {
    if (kind == Attempt::Newton || kind == Attempt::PhysicalAmounts) return Retry::None;
    const bool step = !fatal && status == Ipopt::ERROR_IN_STEP_COMPUTATION;
    if (c.has_reaction && !fatal && status == Ipopt::LOCAL_INFEASIBILITY && topology == TopologyEvent::None) return Retry::Source;
    if (c.has_reaction) return (non_error && ((status == Ipopt::RESTORATION_FAILURE && stop == core::Stop::stalled) || stop == core::Stop::budget_exhausted))
        || ((non_error || step) && topology == TopologyEvent::PhaseDisappeared) ? Retry::PhysicalAmounts : Retry::None;
    const auto& p = c.problem;
    const bool stalled_with_pinned_vapor = step && stop == core::Stop::stalled && topology == TopologyEvent::None
        && declared_pinned_vapor(p);
    return !fatal && topology != TopologyEvent::PhaseDisappeared && (status == Ipopt::LOCAL_INFEASIBILITY || status == Ipopt::MAXITER_EXCEEDED
        || (step && topology == TopologyEvent::PhasesCoalesced) || stalled_with_pinned_vapor
        || ((status == Ipopt::SUCCESS || status == Ipopt::STOP_AT_ACCEPTABLE_POINT || status == Ipopt::FEASIBLE_POINT_FOUND)
            && (topology == TopologyEvent::PhasesCoalesced || candidate == Candidate::Unstable))) ? Retry::Source : Retry::None;
}


namespace {
template<class Base>
struct Correction {
    PhasePointValues<Base> phase;
    PointEvaluationValues<Base> rows;
};
using CorrectorPoint = Correction<double>;

template<class Base>
Correction<Base> evaluate_point(const CompiledSystem& c, const std::vector<Base>& x, EquilibriumResult& result,
    const DriverLimits* limits, bool complete, bool count = true) {
    if (core::CalculationWork::stop_at("row evaluation")) throw BudgetExhausted("calculation work budget");
    if (limits) {
        limits->check();
        if (!limits->spend(limits->evaluations, limits->evaluation_cap)) throw BudgetExhausted("row evaluation limit");
    }
    if (count) ++result.evaluations;
    auto at = c.prepare_values(x, !complete, &result.first_numerical_failure);
    if constexpr (std::is_same_v<Base, double>) {
        if (limits && limits->admit)
            if (const auto cause = limits->admit(at)) throw std::domain_error(*cause);
    }
    auto rows = c.evaluate_at(at);
    return {std::move(at), std::move(rows)};
}

template<class Base>
Correction<Base> polish(const CompiledSystem& c, std::vector<Base> point, EquilibriumResult& result,
    core::Scope& scope, const DriverLimits* limits, bool newton, bool trial,
    const std::vector<double>& lower, const std::vector<double>& upper) {
    constexpr bool wide = !std::is_same_v<Base, double>;
    using Matrix = Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using Vector = typename PhysicalProjection<Base>::Vector;
    const auto bounded = [&](std::vector<Base>& x) {
        if constexpr (wide) {
            if (!wide_math::isfinite(maximum_abs(x))) return false;
        } else {
            c.pin_liquid_composition(x);
            if (!all_numeric(x)) return false;
        }
        if (lower.empty()) return true;
        if constexpr (!wide) for (const auto& phase : c.shape)
            for (auto i : phase.x)
                if (x[i] > upper[i] && x[i] <= 4 * std::numeric_limits<double>::epsilon()) x[i] = upper[i];
        for (std::size_t i = 0; i < x.size(); ++i)
            if (x[i] < lower[i] || x[i] > upper[i]) return false;
        return true;
    };
    const auto on_branch = [&](const auto& at) {
        if constexpr (wide) return true;
        else {
            if (!trial || c.log_charge_rows.empty()) return true;
            EquilibriumResult view;
            view.coordinates = at.point;
            for (std::size_t p = 0; p < at.shape.size(); ++p) {
                const double total = sum(at.composition[p]);
                if (!(total > 0.0 && std::isfinite(total))) return false;
                for (auto i : at.shape[p].x) view.coordinates[i] -= std::log(total);
            }
            const auto branch = check_density_branches(c, view, {}, true, scope, limits);
            if (!branch.accepted) core::retain_failure(result.first_numerical_failure, branch.message, "trial branch admission");
            return branch.accepted;
        }
    };
    if (!bounded(point)) throw std::domain_error("Newton seed bounds");
    auto current = evaluate_point(c, point, result, limits, false);
    if (!on_branch(current.phase)) throw std::domain_error("trial seed left its density branch");
    const auto numerical = [&](const auto& phase, auto values, std::size_t width = 1, const PhasePointValues<Base>* sizes = nullptr) {
        if constexpr (wide) return c.trace_moiety_relative(phase, std::move(values), width, sizes);
        else return c.numerical_rows(phase, std::move(values), width, sizes);
    };
    const auto classified = [&](const auto& at) {
        return maximum_abs(c.classified_residuals(at.phase, at.rows.values));
    };
    std::optional<Correction<Base>> best;
    const Base tolerance = c.problem.solver_options.value(policy::row);
    const auto n = static_cast<Eigen::Index>(point.size());
    double damping = 1.0;
    Base contraction = 1.0;
    bool trial_recovery = false;
    core::ResidualHistory raw_history, classified_history;
    for (std::size_t step = 0; step < policy::EQUILIBRIUM_MAX_ITERATIONS.value; ++step) {
        if (limits) {
            limits->check();
            if (newton && limits->iterations_spent()) throw BudgetExhausted("Newton iteration limit");
        }
        const auto rows = numerical(current.phase, current.rows.values);
        const Base norm = maximum_abs(rows);
        Base classified_norm = norm;
        if constexpr (!wide) classified_norm = classified(current);
        const bool ready = norm <= tolerance && classified_norm <= tolerance;
        const bool final_correction = newton && norm <= tolerance;
        const bool extension = !trial_recovery && step >= policy::EQUILIBRIUM_POLISH_STEPS.value;
        if (extension && norm <= tolerance && !newton) break;
        if constexpr (!wide) if (trial_recovery && std::isfinite(norm) && std::isfinite(classified_norm)) {
            raw_history.push(norm);
            classified_history.push(classified_norm);
            const auto misses = [&](const core::ResidualHistory& history, double residual) {
                const auto rate = history.contraction();
                return rate && residual * std::pow(*rate, policy::EQUILIBRIUM_MAX_ITERATIONS.value - step) > tolerance;
            };
            if (misses(raw_history, norm) && misses(classified_history, classified_norm)) break;
        }
        const auto entries = numerical(current.phase, c.jacobian_at(current.phase), n);
        const Eigen::Map<const Matrix> jacobian(entries.data(), n, n);
        if (!wide_math::isfinite(norm) || !jacobian.allFinite()) {
            if (wide || final_correction) throw std::domain_error("nonfinite defining rows or Jacobian");
            break;
        }
        PhysicalProjection<Base> projection;
        const auto lu = [&] {
            if constexpr (wide) {
                projection = physical_projection(c, current.phase);
                return Matrix(jacobian * projection.scale.asDiagonal()).fullPivLu();
            } else return jacobian.fullPivLu();
        }();
        result.last_rank = core::numerical_rank(lu, "numerical");
        if (lu.rank() != n && (newton || !c.log_charge_rows.empty())) {
            auto failure = core::refusal("Newton defining Jacobian is rank deficient");
            failure.stop = core::Stop::singular;
            failure.residual = double(norm);
            core::retain_first(result.first_numerical_failure, failure);
            if (wide || final_correction) throw std::domain_error(failure.cause);
            break;
        }
        const Eigen::Map<const Vector> f(rows.data(), n);
        Vector delta = lu.solve(-f);
        if (!delta.allFinite()) {
            if (wide || final_correction) throw std::domain_error("nonfinite Newton direction");
            break;
        }
        if constexpr (wide) {
            const auto u = c.row_uncertainty_at(current.phase, {});
            if (!u.cause.empty()) throw std::domain_error(u.cause);
            const auto floor = core::canonical_row_floor(jacobian, projection.scale,
                Eigen::Map<const Vector>(u.terms.data(), n), Eigen::Map<const Vector>(u.inner.data(), n));
            const auto e = core::linear_error(jacobian, f, projection.gradient, floor, Vector::Ones(n), projection.scale, &lu, &delta);
            if (!e.cause.empty()) throw std::domain_error(e.cause);
            const auto radius = physical_radius(c, current.phase, e.radius);
            result.linear_solve_diagnostics = LinearSolveDiagnostics{"canonical_defining_rows", "", double(norm),
                double(e.floor.maxCoeff()), double(e.inverse_norm), double(e.condition), double(radius),
                std::numeric_limits<Base>::digits, step};
            const bool at_floor = (f.cwiseAbs().array() <= floor.array()).all()
                && e.correction.cwiseAbs().maxCoeff() <= e.floor.maxCoeff();
            if (ready && radius <= policy::MIXTURE_FORWARD_ERROR.value
                && (delta.cwiseAbs().maxCoeff() <= policy::EQUILIBRIUM_POLISH_CORRECTION.value || at_floor))
                return current;
            delta.array() *= projection.scale.array();
        } else if (!newton && ready) {
            const double relative = delta.cwiseQuotient(coordinate_scale(c, current.phase, n)).template lpNorm<Eigen::Infinity>();
            if (relative <= policy::EQUILIBRIUM_POLISH_CORRECTION.value) {
                if (!best && !trial && !c.problem.solver_options.nested_solve) {
                    result.last_rank = core::conditioning(lu, "numerical", step, "endpoint", {current.phase.temperature, current.phase.pressure});
                    auto observation = result.last_rank->observation;
                    if (observation.available) observation.cause = "inner_floor_unavailable";
                    core::observe_conditioning(*result.last_rank, std::move(observation));
                }
                break;
            }
        }
        if (final_correction) damping = 1.0;
        double trial_limit = 1.0;
        if constexpr (!wide) if (trial) {
            double largest = 0.0;
            for (const auto& phase : c.shape) {
                for (auto i : phase.x) largest = std::max(largest, std::abs(delta[i]));
                largest = std::max(largest, std::abs(delta[phase.volume]));
            }
            if (largest > policy::EQUILIBRIUM_TRIAL_LOG_STEP.value)
                trial_limit = policy::EQUILIBRIUM_TRIAL_LOG_STEP.value / largest;
            damping = std::min(damping, trial_limit);
        }
        if (newton) {
            ++result.iterations;
            if (limits) ++limits->consumed;
        }
        bool moved = false;
        const Base target = extension ? contraction * norm : norm;
        double proposal = trial && !trial_recovery ? 1.0 : damping;
        for (int backtrack = 0; backtrack < (final_correction ? 1 : trial ? 3 : 4); ++backtrack, proposal *= 0.5) {
            const double alpha = std::min(proposal, trial_limit);
            auto next = shifted_coordinates(current.phase.point, delta, Base(alpha));
            // Classify the full step itself, even if it rounds back to the seed.
            // A refusal must reach the driver for Ipopt fallback, never best-point selection.
            if constexpr (!wide) if (final_correction) {
                if (!bounded(next)) throw std::domain_error("Newton correction outside bounds");
                return evaluate_point(c, next, result, limits, false);
            }
            if (!bounded(next) || next == current.phase.point) continue;
            try {
                auto at = evaluate_point(c, next, result, limits, false);
                const auto metric = maximum_abs(numerical(at.phase, at.rows.values, 1, &current.phase));
                if (!(metric < target || (metric < norm && metric <= tolerance)
                    || (final_correction && wide_math::isfinite(metric))) || !on_branch(at.phase)) continue;
                if constexpr (!wide) {
                    if (classified(at) <= std::max(tolerance, classified(best ? *best : current))) best.reset();
                    else if (!best) best.emplace(std::move(current));
                }
                current = std::move(at);
                if (trial_recovery && alpha == trial_limit) {
                    raw_history.clear();
                    classified_history.clear();
                }
                contraction = norm > 0.0 ? metric / norm : 1.0;
                damping = std::min(1.0, 2 * alpha);
                moved = true;
                break;
            } catch (const BudgetExhausted&) {
                throw;
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(result.first_numerical_failure, error, "row correction");
            }
        }
        if constexpr (wide) {
            if (!moved) throw std::domain_error("no admissible wide Newton step");
            continue;
        } else if (trial && !moved && !ready) {
            if (!trial_recovery) {
                trial_recovery = true;
                damping = 1.0;
            } else if (shifted_coordinates(current.phase.point, delta, damping) != current.phase.point) {
                damping *= 0.125;
            } else break;
            continue;
        }
        if (!moved) break;
        if (newton && step + 1 == policy::EQUILIBRIUM_MAX_ITERATIONS.value)
            throw BudgetExhausted("Newton iteration limit before final correction");
    }
    if constexpr (wide) throw BudgetExhausted("wide correction iteration limit");
    return best ? std::move(*best) : std::move(current);
}

std::vector<std::size_t> positive_solids(const CompiledSystem& c) {
    std::vector<std::size_t> indices;
    for (std::size_t s = 0; s < c.solids.size(); ++s) if (c.solids[s].present) indices.push_back(s);
    return indices;
}

// Project the defining-row residual and arithmetic floor onto small amounts
// and candidate costs only when the provisional support needs a decision.
std::string solid_margins(const CompiledSystem& c, const CorrectorPoint& point,
    std::vector<double>& margins, EquilibriumResult& result) {
    using namespace action_detail;
    const auto& at = point.phase;
    const auto n = at.point.size();
    const auto j = matrix(c.jacobian_at(at), n, n);
    const EquilibratedFactor factor(j);
    if (factor.status() != Status::Available) return "singular solid classification";
    core::retain_rank(result.rank_records, factor.lu, "solid_classification");
    const auto uncertainty = c.row_uncertainty(at);
    if (!uncertainty.cause.empty()) return uncertainty.cause;
    const Vector floor = row_floor(j, physical_scale(c, at), uncertainty);
    Matrix gradients = Matrix::Zero(c.solids.size(), n);
    RowSeriesWorkspace geometry(at);
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        const auto& solid = c.solids[s];
        if (!solid.column) continue;
        if (solid.present) gradients(s, *solid.column) = 1;
        else {
            gradients.row(s).segment(c.primal_size, c.rank) = vector(solid.balance).transpose();
            RowSeriesErrors budget;
            budget.projected_solid = s;
            const auto rows = c.row_series(geometry, {at.point}, Series(c.extended_control_width()), 0, false, false, {}, true, &budget);
            if (!budget.reference_cause.empty()) return budget.reference_cause;
            if (rows.energy != PropertyActionStatus::Available) return "solid cost uncertainty unavailable";
            margins[s] = budget.solid_affinity[s].radius();
        }
    }
    const auto error = core::linear_error(j, vector(point.rows.values), gradients, floor, factor.row, factor.column, &factor.lu);
    if (!error.cause.empty()) return error.cause;
    for (std::size_t s = 0; s < margins.size(); ++s) margins[s] += error.radius[s];
    return all_numeric(margins) ? "" : "nonfinite solid classification uncertainty";
}

template<class Correct>
std::string classify_solids(CompiledSystem& c, CorrectorPoint& at, EquilibriumResult& result, core::Scope& scope, Correct correct) {
    const auto count = c.solids.size();
    const double tolerance = c.problem.solver_options.value(policy::row);
    std::set<std::vector<bool>> visited;
    std::optional<PhasePoint> baseline;
    std::vector<double> cost_errors;
    for (std::size_t round = 0; round <= count; ++round) {
        result.solid_classification_errors.clear();
        result.solid_weak.assign(count, false);
        result.tied_with.assign(count, {});
        auto point = at.phase.point;
        bool project = false, removed = false;
        std::vector<bool> support;
        for (std::size_t s = 0; s < count; ++s) {
            const auto& solid = c.solids[s];
            support.push_back(solid.present);
            if (!solid.column) continue;
            // Screen only well-separated states out of the projection. The
            // row tolerance alone cannot resolve a near-zero inactive slack.
            const double near = std::max(tolerance, std::sqrt(std::numeric_limits<double>::epsilon()));
            project |= solid.present ? point[*solid.column] <= tolerance * c.feed_total
                                     : c.solid_affinity(at.phase, s) >= -near;
        }
        if (round) scope.probe("solid_support_correction", double(std::count(support.begin(), support.end(), true)), round);
        if (!visited.insert(support).second) return "repeated solid support";
        std::vector<double> margins(count);
        const bool nonpositive = std::any_of(c.solids.begin(), c.solids.end(), [&](const auto& solid) {
            return solid.present && point[*solid.column] <= 0;
        });
        if (project && !nonpositive) {
            const auto cause = solid_margins(c, at, margins, result);
            result.solid_classification_errors = margins;
            if (!cause.empty()) return cause;
        }
        for (std::size_t s = 0; s < count; ++s) {
            auto& solid = c.solids[s];
            if (solid.present && point[*solid.column] <= margins[s]) {
                point[*solid.column] = 0;
                solid.present = false;
                removed = true;
            }
        }
        if (removed) {
            at = correct(point);
            continue;
        }
        const bool feasible = maximum_abs(c.classified_residuals(at.phase, at.rows.values)) <= tolerance;
        if (baseline && feasible) {
            try {
                const auto [delta, error] = solid_gibbs_change(c, *baseline, at.phase, cost_errors);
                if (!(std::isfinite(delta) && std::isfinite(error) && delta < -error))
                    return "unresolved solid Gibbs decrease: change " + core::optional_number(delta)
                        + ", error " + core::optional_number(error);
            } catch (const std::domain_error& failure) {
                return failure.what();
            }
            baseline.reset();
        }
        const auto present = positive_solids(c);
        std::vector<std::size_t> entrants, exchanges;
        std::vector<double> costs;
        for (std::size_t s = 0; s < count; ++s) {
            const auto& solid = c.solids[s];
            if (!solid.column || solid.present) continue;
            const double affinity = c.solid_affinity(at.phase, s);
            if (!std::isfinite(affinity)) return "nonfinite solid affinity";
            if (affinity > tolerance) {
                if (!(affinity > margins[s])) return "unresolved solid affinity";
                entrants.push_back(s);
                costs.push_back(-affinity);
            } else if (std::abs(affinity) <= std::max(tolerance, margins[s])) {
                if (!present.empty()) {
                    Eigen::MatrixXd a(c.rank, present.size());
                    for (std::size_t j = 0; j < present.size(); ++j)
                        a.col(j) = action_detail::vector(c.solids[present[j]].balance);
                    const auto b = action_detail::vector(solid.balance);
                    const Eigen::VectorXd weights = a.fullPivLu().solve(b);
                    if ((a * weights - b).lpNorm<Eigen::Infinity>() <= policy::ADDITION_MATERIAL_BALANCE.value) {
                        if (std::abs(affinity) <= margins[s]) {
                            for (std::size_t j = 0; j < present.size(); ++j)
                                if (weights[j] != 0) result.tied_with[s].push_back(c.problem.solids[present[j]].name);
                            // Ipopt may have put the entire tied inventory on a later copy.
                            if (result.tied_with[s].size() == 1)
                                for (std::size_t j = 0; j < present.size(); ++j)
                                    if (weights[j] > 0 && s < present[j]) exchanges.push_back(s);
                        } else if (affinity > 0) {
                            // A cheaper polymorph can be resolved inside the row tolerance.
                            exchanges.push_back(s);
                        }
                    }
                }
                result.solid_weak[s] = result.tied_with[s].empty();
            }
        }
        if (!exchanges.empty()) {
            exchanges.insert(exchanges.end(), present.begin(), present.end());
            std::sort(exchanges.begin(), exchanges.end());
            const auto status = reduce_solid_face(c, point, exchanges, result);
            if (status != InventoryStatus::Optimal) return inventory_cause(status);
            at = correct(point);
            continue;
        }
        if (entrants.empty()) return {};
        const auto transfer = solid_donor_transfer(c, at.phase, entrants, costs);
        if (transfer.status != InventoryStatus::Optimal) return inventory_cause(transfer.status);
        double gain = 0, addition_error = 0;
        for (std::size_t j = 0; j < entrants.size(); ++j) {
            const auto s = entrants[j];
            gain -= costs[j] * transfer.amounts[s];
            addition_error += margins[s] * transfer.amounts[s];
        }
        if (!(gain > addition_error)) return "no resolved conserving solid addition";
        if (feasible) {
            baseline = at.phase;
            cost_errors = margins;
            for (auto s : present) cost_errors[s] = std::abs(c.solid_affinity(at.phase, s));
        }
        // The LP vertex selects a support. Do not force the liquid to its
        // depleted vertex: Newton starts from the current fluid composition.
        std::vector<std::size_t> selected;
        for (const auto& group : {present, entrants}) for (auto s : group) {
            auto& solid = c.solids[s];
            solid.present = transfer.amounts[s] > 0;
            if (solid.present) selected.push_back(s);
            point[*solid.column] = transfer.amounts[s];
        }
        const auto status = reduce_solid_face(c, point, selected, result);
        if (status != InventoryStatus::Optimal) return inventory_cause(status);
        for (auto s : selected) if (c.solids[s].present && !support[s]) point[*c.solids[s].column] = 0;
        at = correct(point);
    }
    return "solid selection round limit";
}

bool classify_held(CompiledSystem& c, CorrectorPoint& point, EquilibriumResult& result,
    const std::vector<double>& optimizer, core::Scope& scope, const DriverLimits* limits, bool trial,
    std::optional<CorrectorPoint>& unheld) {
    const double tolerance = c.problem.solver_options.value(policy::row);
    const auto residual = c.classified_residuals(point.phase, point.rows.values);
    if (maximum_abs(residual) <= tolerance) return true;
    const auto box = composition_box(c);
    const double push = result.solver_settings.at("bound_push");
    auto seed = point.phase.point;
    const bool eligible = !trial && !c.reaction_relaxed_split && result.attempt != Attempt::Warm
        && endpoint_topology(c, seed, &point.phase).event == TopologyEvent::None;
    std::vector<std::size_t> held;
    for (std::size_t i = 0; i < c.rows.size(); ++i) {
        auto& row = c.rows[i];
        if (row.kind != RowKind::Chemical || residual[i] <= tolerance) continue;
        const auto& support = c.problem.phases[row.phase].support;
        const auto column = c.shape[row.phase].x[std::find(support.begin(), support.end(), row.index) - support.begin()];
        const double bound = std::log(box[row.index]);
        if (optimizer[column] - bound > push * std::max(1.0, std::abs(bound))) continue;
        if (trial) result.bound_species.push_back(row.index);
        if (!eligible) continue;
        row.held_column = column;
        seed[column] = std::log(policy::EQUILIBRIUM_HELD_FRACTION.value);
        held.push_back(i);
    }
    if (held.empty()) return true;
    unheld.emplace(std::move(point));
    point = polish(c, seed, result, scope, limits, false, false, {}, {});
    if (maximum_abs(point.rows.values) > tolerance) return false;
    const auto affinity = [&](const Row& row) {
        return c.chemical_row(point.phase, row.phase, row.index, point.phase.composition[row.phase][row.index]);
    };
    bool released = false;
    for (auto i : held) if (affinity(c.rows[i]) <= 0.0) {
        c.rows[i].held_column.reset();
        released = true;
    }
    if (released) point = polish(c, point.phase.point, result, scope, limits, false, false, {}, {});
    for (auto i : held) {
        const auto& row = c.rows[i];
        const double a = affinity(row), x = point.phase.composition[row.phase][row.index];
        const double violation = point.phase.amount[row.phase] * x / c.feed_total_at(point.phase) * a;
        if (row.held_column && a > 0.0 && violation <= tolerance)
            result.held_species.push_back({row.phase, row.index, x, a, violation});
        else if (row.held_column || std::abs(a) > tolerance) return false;
    }
    return true;
}

bool admit_branch(const CompiledSystem& c, EquilibriumResult& result, core::Scope& scope, const DriverLimits* limits,
    SpinodalWorkspace* spinodal = nullptr, StartOrigin origin = StartOrigin::Internal) {
    if (!result.success) return false;
    try {
        const auto branch = c.mode_count ? admit_null_mode(c, result, spinodal) : check_density_branches(c, result, {}, true, scope, limits);
        if (branch.accepted) return true;
        if (branch.failure == BranchFailure::PackingInversion && origin == StartOrigin::PublicDeclaration
            && c.component_count() > 1 && declared_pinned_vapor(c.problem) && recovery_eligible(c))
            result.retry = Retry::Source;
        result.message = branch.message;
        core::retain_failure(result.first_numerical_failure, branch.message, "density branch admission");
    } catch (const BudgetExhausted& error) {
        result.message = error.what();
        reject_elapsed(result, scope, limits);
        return false;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        result.message = error.what();
        core::retain_failure(result.first_numerical_failure, error, "density branch admission");
    }
    refuse(result);
    return false;
}

// A failed stage contributes its actual work and first cause to the selected attempt.
struct StageState {
    StageWork work;
    std::optional<core::Convergence> limit;

    void add(const EquilibriumResult& result, Work counts = Work::Accumulated) {
        work.add(result, counts);
        if (!result.success) retain_limit(limit, solve_refusal(result));
    }

    EquilibriumResult finish(EquilibriumResult result) {
        add(result);
        result.iterations = work.iterations;
        result.evaluations = work.evaluations;
        result.hessian_calls = work.hessian_calls;
        if (!result.success) result.limit_record = std::move(limit);
        std::move(work).publish_observations(result);
        return result;
    }
};

EquilibriumResult run_ipopt_or_newton(const CompiledSystem& declared, const std::vector<double>& initial,
    EquilibriumResult result, core::Scope& scope, std::vector<double>* attempt, const DriverLimits* limits, Attempt kind,
    const std::shared_ptr<const OptimizerState>& warm, bool predicted, bool trial, EquilibriumAttemptReporting reporting,
    int handoff_iterations = 0, SpinodalWorkspace* spinodal = nullptr, StartOrigin origin = StartOrigin::Internal) {
    auto& record = result.convergence;
    record.residual = NAN;
    core::stopping_criterion(record, declared.problem.solver_options, policy::row);
    const double tolerance = record.criterion->value;
    const bool newton = kind == Attempt::Newton, physical = kind == Attempt::PhysicalAmounts, gibbs = !declared.feasibility_cell();
    result.attempt = kind;
    Ipopt::SmartPtr<GibbsMinimizer> nlp;
    try {
        if (limits) {
            if (limits->attempt_cap && limits->attempts >= limits->attempt_cap)
                limits->exhausted = limits->deny(core::WorkLimit::attempts);
            limits->check();
            ++limits->attempts;
        }
        if (core::CalculationWork::stop_at("driver attempt")) throw BudgetExhausted("calculation work budget");
        if (declared.problem.spinodal) spinodal_search(declared, limits, NAN, nullptr, nullptr, spinodal);
        nlp = new GibbsMinimizer(declared, initial, &scope, limits, physical, reporting.log_packing_lower_bound, spinodal);
        Ipopt::SolverReturn status = Ipopt::SUCCESS;
        bool fatal = false;
        const auto cap = limits ? limits->attempt_iterations : static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value);
        const auto remaining = limits ? limits->iterations - std::min(limits->iterations, limits->consumed) : cap;
        if (!newton) {
            result.solver_status = solver_status_name(Ipopt::UNASSIGNED);
            if (const char* file = std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE")) result.diagnostic_options_file = file;
            nlp->begin_ipopt();
            const auto warm_start = [&](double bound) {
                if (!warm || !nlp->initialize_warm(*warm, bound, predicted)) return false;
                result.attempt = Attempt::Warm;
                return true;
            };
            const double seconds = limits ? std::max(0.0, std::chrono::duration<double>(
                limits->deadline - std::chrono::steady_clock::now()).count()) : 0.0;
            const auto [initialized, returned] = run_ipopt(nlp,
                tolerance * (gibbs ? policy::EQUILIBRIUM_INNER_TOLERANCE_FACTOR.value : 1.0),
                handoff_iterations ? handoff_iterations : static_cast<int>(std::min(remaining, cap)), seconds, true, 1.0 / declared.feed_total,
                &result.solver_settings, tolerance, warm_start, &result.linear_solver, nlp->amount_limited(),
                !gibbs, declared.problem.pressure.free, !declared.has_reaction && declared.problem.phases.size() > 1,
                reporting.positive_liquid_restart && !physical);
            status = nlp->status();
            fatal = initialized != Ipopt::Solve_Succeeded
                || (returned <= Ipopt::Invalid_Problem_Definition && returned != Ipopt::Invalid_Number_Detected);
            nlp->finish_ipopt(int(initialized), int(returned), predicted, physical);
            const auto capture_driver = [&] {
                result.iterations = nlp->iterations();
                result.evaluations = nlp->evaluations();
                result.hessian_calls = nlp->hessian_calls();
                result.solver_status = solver_status_name(status);
                if (fatal) result.solver_status += "; Ipopt returned " + application_return_name(returned);
            };
            nlp->publish_observations(result);
            capture_driver();
            nlp->rethrow_callback_defects();
            if (nlp->step_rule_error()) throw PhaseAmountStepError(*nlp->step_rule_error());
            if (nlp->last_prepared() && nlp->last_rows())
                retain_endpoint_rows(declared, *nlp->last_prepared(), *nlp->last_rows(), result, record);
        }
        if (limits) limits->check();
        const bool time_limit = status == Ipopt::CPUTIME_EXCEEDED || status == Ipopt::WALLTIME_EXCEEDED;
        const bool budget = status == Ipopt::MAXITER_EXCEEDED || time_limit;
        const bool correct = !fatal && (budget || status == Ipopt::SUCCESS || status == Ipopt::STOP_AT_ACCEPTABLE_POINT
            || status == Ipopt::STOP_AT_TINY_STEP || status == Ipopt::FEASIBLE_POINT_FOUND || status == Ipopt::RESTORATION_FAILURE);
        const auto& optimizer = nlp->solution();
        const auto& cached = nlp->last_prepared();
        const auto& cached_rows = nlp->last_rows();
        const bool reuse = cached && cached_rows && cached->point == optimizer;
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
        const auto correct_from = [&](const auto& point) {
            return polish(c, point, result, scope, limits, newton, trial, lower, upper);
        };
        const bool disappeared = correct && c.has_reaction && c.shape.size() > 1 && !c.free_intensive_count
            && check_topology(c, full).event == TopologyEvent::PhaseDisappeared;
        const bool polish_endpoint = correct && !disappeared;
        std::string solid_failure;
        if (polish_endpoint && c.solids.size() > 1) {
            const auto status = reduce_solid_face(c, full, positive_solids(c), result);
            if (status != InventoryStatus::Optimal) solid_failure = inventory_cause(status);
        }
        auto at = polish_endpoint && solid_failure.empty() ? correct_from(full) : evaluate_point(c, full, result, limits, true);
        if (polish_endpoint && !c.solids.empty() && solid_failure.empty())
            solid_failure = classify_solids(c, at, result, scope, correct_from);
        for (const auto& solid : c.solids) result.solid_present.push_back(solid.present);
        if (trial && status == Ipopt::SUCCESS && !newton) {
            const auto before = check_topology(c, full), after = endpoint_topology(c, at.phase.point, &at.phase);
            if (std::max(largest_difference(before.log_packing, after.log_packing),
                largest_difference(before.compositions.front(), after.compositions.front())) > policy::PHASE_COINCIDENCE_DISTANCE.value) {
                auto original = evaluate_point(c, full, result, limits, true);
                if (original.rows.objective < std::min(0.0, at.rows.objective)) at = std::move(original);
            }
        }
        std::optional<CorrectorPoint> unheld;
        const bool held_ok = !gibbs || newton || status != Ipopt::SUCCESS || optimizer.empty()
            || !result.diagnostic_options_file.empty() || classify_held(c, at, result, optimizer, scope, limits, trial, unheld);
        // Materializing the returned state uses the complete geometry; the corrector already counted this point.
        if (polish_endpoint) {
            // Verify inactive rows before canonicalizing the published coordinates.
            for (std::size_t r = 0; !c.solids.empty() && r < c.rows.size(); ++r) {
                const auto& row = c.rows[r];
                if (row.kind == RowKind::SolidAffinity && !c.solids[row.index].present &&
                    std::abs(at.rows.values[r]) <= tolerance)
                    at.phase.point[*c.solids[row.index].column] = 0;
            }
            at = evaluate_point(c, at.phase.point, result, limits, true, false);
        }
        if (attempt && !fatal && (newton || !optimizer.empty())) *attempt = unheld ? unheld->phase.point : at.phase.point;
        retain_endpoint_rows(c, at.phase, std::move(at.rows), result, record);
        record.stop = correct ? core::classify(record.residual, *record.criterion, record.floor, {}, budget)
            : status == Ipopt::INVALID_NUMBER_DETECTED ? core::Stop::nonfinite
            : status == Ipopt::DIVERGING_ITERATES ? core::Stop::left_domain
            : fatal || status == Ipopt::TOO_FEW_DEGREES_OF_FREEDOM ? core::Stop::infeasible : core::Stop::stalled;
        result.requested_tolerance_met = record.residual <= tolerance;
        result.message = core::describe(record);
        const auto* packing_refusal = unheld ? phase_packing_order_refusal(declared, unheld->phase) : nullptr;
        if (!solid_failure.empty()) {
            held_refusal(result, core::Stop::stalled, "solid_classification", "solid classification: " + solid_failure);
            const auto info = inspect_sensitivity(c, at.phase.point);
            result.last_rank = core::NumericalRank{"canonical", at.phase.point.size(), info.rank, info.threshold};
            result.solid_diagnostic_coordinates = at.phase.point;
        } else if (packing_refusal) result.message = packing_refusal;
        else if (!held_ok) held_refusal(result, core::Stop::stalled, "held_complementarity", "held classification did not settle");
        else if (correct && (record.stop == core::Stop::converged
            || (!newton && status == Ipopt::SUCCESS && record.stop == core::Stop::converged_to_floor))) {
            result.candidate = Candidate::Admitted;
            if (newton) result.solver_status = "NEWTON_CONVERGED";
            if (!gibbs) result.constraint_multipliers = newton ? std::vector<double>(c.rows.size()) : nlp->constraint_multipliers();
        }
        result = admit_and_publish(c, at.phase, std::move(result), scope, limits, endpoint_topology(c, at.phase.point, &at.phase));
        if (result.success && unheld) {
            if (admit_branch(declared, result, scope, limits, spinodal) && attempt) *attempt = at.phase.point;
        }
        if (!result.success) {
            if (result.attempt == Attempt::Warm && status == Ipopt::MAXITER_EXCEEDED && declared.has_reaction
                && declared.problem.phases.size() == 2 && !declared.free_intensive_count && declared.solids.empty()) {
                const auto topology = endpoint_topology(c, at.phase.point, &at.phase);
                for (std::size_t p = 0; p < topology.amounts.size(); ++p)
                    if (reservoir_applicable(c, p) && topology.amounts[p] <= c.feed_total * record.residual) {
                        result.vanished_amount = topology.amounts[p];
                        result.vanished_composition = topology.compositions[p];
                    }
            }
            result.held_species.clear();
            if (unheld) {
                retain_endpoint_rows(declared, unheld->phase, std::move(unheld->rows), result, record);
                result.requested_tolerance_met = record.residual <= tolerance;
            }
            if (time_limit) record.limit = core::WorkLimit::deadline;
            if (!handoff_iterations && status == Ipopt::MAXITER_EXCEEDED && result.solver_settings.at("max_iter") == static_cast<double>(std::min(remaining, cap)))
                record.limit = limits && remaining <= cap ? core::WorkLimit::iterations : core::WorkLimit::attempt_iterations;
            result.retry = retry_after(result.attempt, declared, correct, fatal, status,
                result.topology_event, record.stop, result.candidate);
            if (result.retry == Retry::None && status == Ipopt::ERROR_IN_STEP_COMPUTATION)
                result.retry = stalled_step_retry(declared, origin, result.attempt, fatal, result.topology_event, record.stop);
        } else if (!newton && !unheld && *result.requested_tolerance_met) {
            result.optimizer_state = nlp->optimizer_state();
        }
    } catch (const BudgetExhausted& error) {
        result.message = error.what();
        reject_elapsed(result, scope, limits);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(result.first_numerical_failure, error, "equilibrium driver");
        result.message = error.what();
        if (Ipopt::IsValid(nlp)) nlp->publish_observations(result);
        refuse(result);
        if (!newton) result.failure = std::current_exception();
    }
    record.iterations = result.iterations;
    record.evaluations = result.evaluations;
    if (!result.success && record.stop != core::Stop::budget_exhausted && !core::CalculationWork::stopped())
        core::retain_first(result.first_numerical_failure, record);
    scope.finish(record);
    return result;
}
} // namespace

EquilibriumResult refine_selected_endpoint(const CompiledSystem& c, EquilibriumResult result,
    core::Scope& scope, const DriverLimits* limits) {
    if (!result.has_state() || !result.prepared_endpoint || c.ideal || !newton_eligible(c)
        || c.problem.temperature.free || !c.problem.pressure.free || c.component_count() < 2
        || c.problem.source_reference || !c.solids.empty() || c.problem.solver_options.nested_solve
        || scope.nested("solve_equilibrium") || core::CalculationWork::stop_at("endpoint estimate")) return result;
    core::Scope span("mixture_precision");
    result.numerical_estimates = equilibrium_numerical_estimates(c, result, result.prepared_endpoint.get(),
        core::CalculationWork::active_limit() != nullptr);
    const auto& estimate = *result.numerical_estimates;
    const double radius = estimate.physical_radius;
    scope.probe("mixture_precision_decision", {*result.temperature, radius}, 0, estimate.cause.c_str());
    if (!estimate.cause.empty() || !std::isfinite(radius) || radius <= policy::MIXTURE_FORWARD_ERROR.value) return result;
    result.linear_solve_diagnostics = LinearSolveDiagnostics{"canonical_defining_rows", ""};
    result.linear_solve_diagnostics->forward_error_estimate = radius;
    if constexpr (std::numeric_limits<WiderScalar>::digits <= std::numeric_limits<double>::digits) {
        result.linear_solve_diagnostics->reason = "extra precision unavailable";
        return result;
    }
    DriverLimits defaults{static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value),
        std::chrono::steady_clock::time_point::max(), result.iterations};
    if (!limits) limits = &defaults;
    const auto before = limits->evaluations;
    [[maybe_unused]] const core::ScopedX87Precision precision;
    auto refined = result;
    refined.numerical_estimates.reset();
    try {
        if (limits->expired() || limits->iterations_spent() || (limits->recovery && limits->caps_spent())
            || core::CalculationWork::stop_at("wide correction")) throw BudgetExhausted("wide correction work limit");
        scope.probe("mixture_precision_activate", {*result.temperature, *result.pressure, radius});
        GibbsMinimizer bounds(c, result.coordinates, nullptr, limits, false);
        std::vector<double> lower(result.coordinates.size(), -INFINITY), upper(lower.size(), INFINITY);
        if (!bounds.physical_bounds(lower, upper)) throw std::domain_error("wide correction bounds unavailable");
        auto corrected = polish(c, std::vector<WiderScalar>(result.coordinates.begin(), result.coordinates.end()),
            refined, scope, limits, true, false, lower, upper);
        const auto& point = corrected.phase.point;
        std::vector<double> exported;
        for (std::size_t i = 0; i < point.size(); ++i) {
            const double value = double(point[i]);
            if (!std::isfinite(value) || value < lower[i] || value > upper[i]) throw std::domain_error("export bounds");
            exported.push_back(value);
        }
        auto at = evaluate_point(c, exported, refined, limits, true);
        retain_endpoint_rows(c, at.phase, std::move(at.rows), refined, refined.convergence);
        auto& record = refined.convergence;
        core::stopping_criterion(record, c.problem.solver_options, policy::row);
        record.stop = core::classify(record.residual, *record.criterion, record.floor, {}, false);
        if (maximum_abs(refined.residuals) > record.criterion->value || record.stop != core::Stop::converged)
            throw std::domain_error("exported defining rows exceed tolerance");
        clear_state(refined);
        refined.requested_tolerance_met = true;
        refined.message = core::describe(record);
        refined.candidate = Candidate::Admitted;
        refined = publish_candidate(c, at.phase, std::move(refined), scope, limits);
        if (!admit_branch(c, refined, scope, limits)) throw std::domain_error(refined.message);
        if (core::CalculationWork::stop_at("returned-point estimate")) throw BudgetExhausted("returned-point work limit");
        refined.numerical_estimates = equilibrium_numerical_estimates(c, refined, point, limits);
        const auto& returned = *refined.numerical_estimates;
        if (!returned.cause.empty()) throw std::domain_error(returned.cause);
        if (!(returned.physical_radius <= policy::MIXTURE_FORWARD_ERROR.value))
            throw std::domain_error("returned-point error target not met");
        refined.evaluations = result.evaluations + (limits->evaluations - before);
        return refined;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(refined.first_numerical_failure, error, "mixture refinement");
        StageWork::publish_observations(refined, result);
        result.iterations = refined.iterations;
        result.evaluations += limits->evaluations - before;
        result.linear_solve_diagnostics->reason = std::string("refinement refused: ") + error.what();
        return result;
    }
}

EquilibriumResult recover_physical_amounts(const CompiledSystem& c, EquilibriumResult result, bool eligible,
    core::Scope& scope, const std::vector<double>* restart, const DriverLimits* limits, std::vector<double>* attempt,
    bool admit_density, std::size_t* declarations, std::size_t declaration_budget, bool* invoked, Work counts,
    EquilibriumAttemptReporting reporting) {
    if (result.success || !eligible || !c.has_reaction || c.feasibility_cell() || !c.solids.empty()
        || core::CalculationWork::stop_at("physical amount retry")
        || (limits && (limits->expired() || limits->iterations_spent() || (limits->recovery && limits->caps_spent())))
        || (declarations && *declarations >= declaration_budget)) return result;
    if (declarations) ++*declarations;
    if (invoked) *invoked = false;
    StageState stages;
    stages.add(result, counts);
    auto retry = structural_result(c, scope);
    std::vector<double> raw;
    try {
        const auto seed = restart ? *restart : boundary_start(c, true, limits, &stages.work);
        if (limits) limits->check();
        if (invoked) *invoked = true;
        retry = run_ipopt_or_newton(c, seed, std::move(retry), scope, &raw, limits,
            Attempt::PhysicalAmounts, {}, false, false, reporting);
        if (admit_density) admit_branch(c, retry, scope, limits);
        if (retry.failure) refuse(retry);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(retry.first_numerical_failure, error, "physical amount retry");
        retry.message = error.what();
    }
    if (attempt && !raw.empty()) *attempt = std::move(raw);
    retry.message += "; amount chart physical_mol; retry after start_amount: " + result.message;
    return stages.finish(std::move(retry));
}

EquilibriumResult run_driver(const CompiledSystem& c, std::vector<double> initial, EquilibriumResult structural,
    core::Scope& scope, std::vector<double>* attempt, const DriverLimits* limits, Attempt kind,
    std::shared_ptr<const OptimizerState> warm, bool predicted, bool trial, Retry runs, EquilibriumAttemptReporting reporting, SpinodalWorkspace* spinodal, StartOrigin origin) {
    SpinodalWorkspace local;
    if (!spinodal && c.problem.spinodal) spinodal = &local;
    DriverLimits shared{static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value), std::chrono::steady_clock::time_point::max()};
    if (kind == Attempt::Newton) warm.reset();
    const auto* work = limits ? limits : warm ? &shared : nullptr;
    std::optional<core::Scope> warm_scope;
    if (warm) warm_scope.emplace("equilibrium_warm_attempt");
    auto result = run_ipopt_or_newton(c, initial, structural, warm_scope ? *warm_scope : scope, attempt, work, kind,
        warm, predicted, trial, reporting, 0, spinodal, origin);
    warm_scope.reset();
    if (!result.success && warm && (result.attempt == Attempt::Warm || result.failure)
        && !core::CalculationWork::stop_at("warm fallback") && !work->expired()) {
        StageState stages;
        stages.add(result);
        auto cold = run_ipopt_or_newton(c, initial, std::move(structural), scope, attempt, work, kind, {}, predicted, trial,
            reporting, 0, spinodal, StartOrigin::WarmFallback);
        if (cold.success && !result.vanished_composition.empty()) {
            cold.vanished_amount = result.vanished_amount;
            cold.vanished_composition = std::move(result.vanished_composition);
        }
        return stages.finish(std::move(cold));
    }
    if (runs == Retry::PhysicalAmounts && result.retry == Retry::PhysicalAmounts)
        return recover_physical_amounts(c, std::move(result), true, scope, &initial, work, attempt, false,
            nullptr, 0, nullptr, Work::Accumulated, reporting);
    return result;
}

BranchCheck admit_null_mode(const CompiledSystem& compiled, EquilibriumResult& result, SpinodalWorkspace* spinodal) {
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
            attempted = spinodal_search(compiled, nullptr, result.molar_densities[0], carried, &attempted, spinodal);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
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
    if (scope.diagnostics_on() && !scope.nested("solve_equilibrium") && result.has_state() && !result.numerical_estimates)
        result.numerical_estimates = compiled ? equilibrium_numerical_estimates(*compiled, result)
            : equilibrium_numerical_estimates(model, result);
    scope.finish(result.convergence);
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
// Fixed-T coexistence in ln density after eliminating pressure, composition, and amount.
template<class Real>
struct TwoDensityRows {
    Eigen::Matrix<Real, 2, 1> residual;
    Eigen::Matrix<Real, 2, 2, Eigen::RowMajor> jacobian;
    Real floor;
};

template<class Real>
TwoDensityRows<Real> two_density_rows(const PureIsothermalValues<Real>& l, const PureIsothermalValues<Real>& v,
    Real vl, Real vv, Real ul, Real uv, Real temperature) {
    const Real rt = GAS_CONSTANT_J_PER_MOL_K * temperature;
    const Real dp = (l.pressure - v.pressure) * vl / rt;
    const Real gl = vl * l.derivative.gradient[1], gv = vv * v.derivative.gradient[1];
    const Real dm = (ul - uv) + (l.derivative.value - v.derivative.value) - (gl - gv);
    const Real kl = l.pressure_density_derivative / rt, kv = v.pressure_density_derivative / rt;
    const Real scale = 1.0 + wide_math::abs(ul - uv) + wide_math::abs(l.derivative.value)
        + wide_math::abs(v.derivative.value) + wide_math::abs(gl) + wide_math::abs(gv);
    TwoDensityRows<Real> rows;
    rows.residual << dp, dm;
    rows.jacobian << kl - dp, -vl / vv * kv, kl, -kv;
    rows.floor = std::numeric_limits<Real>::epsilon() * scale + vl * l.derivative.gradient_floor + vv * v.derivative.gradient_floor;
    return rows;
}

template<class Matrix>
void retain_precision(EquilibriumResult& result, const Matrix& j, double norm, double floor, double export_shift = 0) {
    using Real = typename Matrix::Scalar;
    const auto lu = j.fullPivLu();
    if (lu.rank() != 2) throw std::domain_error("two-density Jacobian rank");
    const double inverse = double(lu.inverse().cwiseAbs().rowwise().sum().maxCoeff());
    const double error = inverse * (norm + floor) + export_shift;
    const double condition = double(j.cwiseAbs().rowwise().sum().maxCoeff()) * inverse;
    result.linear_solve_diagnostics = LinearSolveDiagnostics{"one_component_two_density_reduction",
        "", norm, floor, inverse, condition, error, std::numeric_limits<Real>::digits, 0, "endpoint"};
}

void two_density_evaluation(EquilibriumResult& result, const DriverLimits* limits) {
    if (limits) {
        limits->check();
        if (!limits->spend(limits->evaluations, limits->evaluation_cap)) throw BudgetExhausted("two-density evaluation limit");
    }
    ++result.evaluations;
}

void two_density_iteration(EquilibriumResult& result, const DriverLimits* limits) {
    if (result.iterations >= policy::EQUILIBRIUM_MAX_ITERATIONS.value
        || (limits && (limits->expired() || limits->iterations_spent()))) throw BudgetExhausted("two-density iteration limit");
    if (limits) ++limits->consumed;
    ++result.iterations;
}

properties::PressurePoint phase_pressure_sample(const PureIsothermalValues<double>& phase, double rt, double rho) {
    const auto fv = phase.derivative.gradient[1];
    const double p = rt * (rho - fv), site = rt * phase.derivative.gradient_floor;
    return {rho, p, phase.pressure_density_derivative, 0,
        properties::pressure_roundoff(rt, rho, fv) + site, site, {}, phase.derivative.first_numerical_failure};
}

bool phase_pressure_replay(const properties::PressurePoint& point, double rt, double p, double tolerance) {
    return properties::pressure_cancellation(point.pressure, point.uncertainty) ||
        !properties::pressure_closure(point, rt, p, tolerance).requested_tolerance_met;
}

struct ChartNeighbor {
    double density, coordinate, from;
};

std::optional<ChartNeighbor> adjacent_chart_density(double coordinate, double density, double packing, bool increase) {
    const double toward = increase ? INFINITY : -INFINITY;
    for (std::size_t i = 0; i < policy::DENSITY_MAX_ITERATIONS.value; ++i) {
        const double next = std::nextafter(coordinate, toward);
        const double rho = 1.0 / (packing / std::exp(next));
        if (rho != density) return ChartNeighbor{rho, next, coordinate};
        coordinate = next;
    }
    return {};
}

PhasePoint refine_two_density(const CompiledSystem& c, PhasePoint at, const std::vector<double>& logs,
    std::size_t vapor, EquilibriumResult& result, const DriverLimits* limits, bool pressure_replay, bool at_working_precision) {
    using Real = WiderScalar;
    using Vector = Eigen::Matrix<Real, 2, 1>;
    [[maybe_unused]] const core::ScopedX87Precision precision;
    const auto liquid = 1 - vapor;
    const Real t = at.temperature;
    const double packing = c.model->packing_fraction_coefficient(double(t), {1.0});
    const Real chart_shift = wide_math::log(Real(packing));
    const auto exported_density = [&](const PhasePoint& endpoint, std::size_t phase) {
        return 1.0 / (packing / std::exp(endpoint.point[c.shape[phase].volume]));
    };
    const auto evaluate = [&](const Vector& u) {
        two_density_evaluation(result, limits);
        const Real vl = wide_math::exp(-u[0]), vv = wide_math::exp(-u[1]);
        const auto l = c.model->pure_isothermal(t, vl), v = c.model->pure_isothermal(t, vv);
        core::retain_first(result.first_numerical_failure, l.derivative.first_numerical_failure);
        core::retain_first(result.first_numerical_failure, v.derivative.first_numerical_failure);
        return std::tuple{two_density_rows(l, v, vl, vv, u[0], u[1], t), v.pressure, v.chemical_potential_over_rt};
    };
    Vector u{Real(logs[liquid]), Real(logs[vapor])};
    auto sample = evaluate(u);
    for (;;) {
        const auto& rows = std::get<0>(sample);
        const Real pressure = std::get<1>(sample);
        const Real potential = std::get<2>(sample);
        const auto lu = rows.jacobian.fullPivLu();
        if (lu.rank() != 2) throw std::domain_error("two-density Jacobian rank");
        const Vector delta = lu.solve(-rows.residual);
        const Real norm = rows.residual.cwiseAbs().maxCoeff();
        const auto endpoint_at_precision = [&] {
            auto point = std::move(at.point);
            point[c.shape[liquid].volume] = double(u[0] + chart_shift);
            point[c.shape[vapor].volume] = double(u[1] + chart_shift);
            point[c.primal_size - 1] = double(pressure);
            point[c.primal_size] = double(potential + at.standard.derivative[0][0]);
            two_density_evaluation(result, limits);
            auto endpoint = c.prepare(point, true, &result.first_numerical_failure);
            const double rt = GAS_CONSTANT_J_PER_MOL_K * double(t);
            const double target = double(pressure);
            const double tolerance = c.model->solver_options().value(policy::density);
            const double rho = exported_density(endpoint, liquid);
            const auto initial_pressure = phase_pressure_sample(endpoint.pure[liquid], rt, rho);
            if (phase_pressure_replay(initial_pressure, rt, target, tolerance)) {
                two_density_evaluation(result, limits);
                const auto current = properties::pressure_closure(
                    properties::wider_pressure(*c.model, double(t), rho, {1.0}), rt, target, tolerance);
                const auto column = c.shape[liquid].volume;
                if (!current.requested_tolerance_met)
                    if (const auto neighbor = adjacent_chart_density(point[column], rho,
                            packing, current.signed_residual_pa < 0)) {
                        two_density_evaluation(result, limits);
                        const auto probe = properties::wider_pressure(*c.model, double(t), neighbor->density, {1.0});
                        if (probe.slope > 0 && std::abs(probe.pressure - target) < std::abs(current.signed_residual_pa)) {
                            point[column] = neighbor->coordinate;
                            two_density_evaluation(result, limits);
                            auto candidate = c.prepare(point, true, &result.first_numerical_failure);
                            const auto rows = c.evaluate_at(candidate);
                            if (candidate.volume[liquid] < candidate.volume[vapor] &&
                                maximum_abs(c.classified_residuals(candidate, rows.values)) <=
                                    c.problem.solver_options.value(policy::row) &&
                                (!limits || !limits->admit || !limits->admit(candidate)))
                                endpoint = std::move(candidate);
                        }
                    }
            }
            const Vector exported(wide_math::log(Real(exported_density(endpoint, liquid))),
                wide_math::log(Real(exported_density(endpoint, vapor))));
            // Estimate at the wider endpoint before adding export displacement. Export residuals
            // are correlated with that displacement and can exaggerate near-critical conditioning.
            const auto checked = at_working_precision ? rows : std::get<0>(evaluate(exported));
            retain_precision(result, checked.jacobian, double(checked.residual.cwiseAbs().maxCoeff()),
                double(checked.floor), double((exported - u).cwiseAbs().maxCoeff()));
            return endpoint;
        };
        const bool small_correction = delta.cwiseAbs().maxCoeff() <= policy::EQUILIBRIUM_POLISH_CORRECTION.value;
        if (norm <= rows.floor || (u + delta).eval() == u || (!at_working_precision && !pressure_replay && small_correction))
            return endpoint_at_precision();
        two_density_iteration(result, limits);
        bool moved = false;
        for (double alpha : {1.0, 0.5, 0.25}) {
            const Vector next = u + Real(alpha) * delta;
            if (!(next[0] > next[1]) || next == u) continue;
            auto tested = evaluate(next);
            if (std::get<1>(tested) <= 0 || std::get<0>(tested).residual.cwiseAbs().maxCoeff() >= norm) continue;
            u = next;
            sample = std::move(tested);
            moved = true;
            break;
        }
        if (!moved) {
            if (!at_working_precision && (!pressure_replay || !small_correction))
                throw std::domain_error("two-density correction did not contract at working precision");
            // Keep the finite row solution. Its exported pressure receives a separate check.
            auto endpoint = endpoint_at_precision();
            if (at_working_precision) result.linear_solve_diagnostics->reason = "no contracting wider correction";
            return endpoint;
        }
    }
}

void report_branch_pressures(const CompiledSystem& c, EquilibriumResult& result, const DriverLimits* limits = nullptr) {
    if (!result.success || !result.phase_pressures.empty() || !one_component_two_density_eligible(c)) return;
    const double t = *result.temperature, target = *result.pressure, rt = GAS_CONSTANT_J_PER_MOL_K * t;
    const double tolerance = c.model->solver_options().value(policy::density);
    const auto replay = [&](double rho) -> std::optional<properties::PressurePoint> {
        try {
            two_density_evaluation(result, limits);
            auto point = properties::wider_pressure(*c.model, t, rho, {1.0});
            core::retain_first(result.first_numerical_failure, point.first_numerical_failure);
            return point;
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            core::retain_failure(result.first_numerical_failure, error, "saturation pressure replay");
            return {};
        }
    };
    for (std::size_t phase = 0; phase < result.molar_densities.size(); ++phase) {
        const double rho = result.molar_densities[phase];
        auto point = phase_pressure_sample(c.model->pure_isothermal(t, 1.0 / rho), rt, rho);
        core::retain_first(result.first_numerical_failure, point.first_numerical_failure);
        if (phase_pressure_replay(point, rt, target, tolerance)) {
            if (auto wide = replay(rho)) point = *wide;
            else point.uncertainty = INFINITY;
        }
        auto closure = properties::pressure_closure(point, rt, target, tolerance);
        if (!closure.requested_tolerance_met) {
            const auto coord = result.coordinates[c.shape[phase].volume];
            const double packing = c.model->packing_fraction_coefficient(t, {1.0});
            if (std::isfinite(point.uncertainty))
                if (const auto neighbor = adjacent_chart_density(coord, point.density, packing, closure.signed_residual_pa < 0))
                    if (const auto adjacent = replay(neighbor->density)) {
                        const auto& lo = adjacent->density < point.density ? *adjacent : point;
                        const auto& hi = adjacent->density < point.density ? point : *adjacent;
                        closure.witness = properties::pressure_witness(lo, hi, rt, target, tolerance,
                            std::minmax(neighbor->from, neighbor->coordinate));
                    }
            result.message += "; phase " + std::to_string(phase + 1) +
                (closure.witness ? " pressure closure limited by the packing chart, residual "
                                 : " pressure closure unresolved, residual ") +
                core::optional_number(closure.signed_residual_pa) + " Pa";
        }
        result.phase_pressures.push_back(closure.achieved_pressure_pa);
        result.phase_pressure_closures.push_back(std::move(closure));
    }
}
} // namespace

OneComponentTwoDensityPoint one_component_two_density_point(const CompiledSystem& c, const std::vector<double>& u,
    std::optional<core::Convergence>* first, const PhasePoint* layout, std::optional<double> shift) {
    const std::size_t liquid = c.problem.phases[0].kind == PhaseKind::Liquid ? 0 : 1, vapor = 1 - liquid;
    if (u.size() != 2) throw std::invalid_argument("two-density point requires two log densities");
    if (!all_numeric(u) || !(u[liquid] > u[vapor])) throw std::domain_error("two-density ordering");
    const double t = c.problem.temperature.value;
    const double packing = shift ? *shift : std::log(c.model->packing_fraction_coefficient(t, {1.0}));
    auto point = layout ? layout->point : c.generic_point();
    for (std::size_t p = 0; p < 2; ++p) {
        point[c.shape[p].x.front()] = 0;
        point[c.shape[p].volume] = packing + u[p];
        if (const auto i = c.shape[p].amount) point[*i] = c.feed_total;
    }
    auto at = c.prepare(point, true, first);
    const auto& v = at.pure[vapor];
    auto rows = two_density_rows(at.pure[liquid], v, at.volume[liquid], at.volume[vapor], u[liquid], u[vapor], t);
    if (liquid != 0) rows.jacobian.col(0).swap(rows.jacobian.col(1));
    at.point[c.primal_size] = v.chemical_potential_over_rt + at.standard.derivative[0][0];
    at.pressure = at.point[c.primal_size - 1] = v.pressure;
    return {std::move(at), {rows.residual[0], rows.residual[1]}, {rows.jacobian.data(), rows.jacobian.data() + 4}, rows.floor};
}

EquilibriumResult one_component_two_density_attempt(const CompiledSystem& c, const std::vector<double>& initial,
    const EquilibriumResult& structural, core::Scope& scope, const DriverLimits* limits, bool refine) {
    auto result = structural;
    auto& record = result.convergence;
    result.attempt = Attempt::Newton;
    record.residual = NAN;
    core::stopping_criterion(record, c.problem.solver_options, policy::row);
    try {
        const double shift = std::log(c.model->packing_fraction_coefficient(c.problem.temperature.value, {1.0}));
        std::vector<double> u{initial[c.shape[0].volume] - shift, initial[c.shape[1].volume] - shift};
        const std::size_t vapor = c.problem.phases[0].kind == PhaseKind::Vapor ? 0 : 1;
        two_density_evaluation(result, limits);
        auto at = one_component_two_density_point(c, u, &result.first_numerical_failure, nullptr, shift);
        const auto improve = [&](std::vector<double> point) {
            try {
                two_density_evaluation(result, limits);
                auto candidate = one_component_two_density_point(c, point, &result.first_numerical_failure, &at.phase, shift);
                if (candidate.phase.pressure > 0 && maximum_abs(candidate.rows) < maximum_abs(at.rows)) {
                    u = std::move(point);
                    at = std::move(candidate);
                    return true;
                }
            } catch (const BudgetExhausted&) {
                throw;
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(result.first_numerical_failure, error, "two-density correction");
            }
            return false;
        };
        auto substituted = u;
        substituted[vapor] += at.rows[1];
        improve(std::move(substituted));
        for (;;) {
            if (limits && (limits->expired() || limits->iterations_spent())) throw BudgetExhausted("two-density work limit");
            retain_endpoint_rows(c, at.phase, c.evaluate_at(at.phase), result, record);
            const double norm = maximum_abs(at.rows);
            const Eigen::Map<const Eigen::Matrix<double, 2, 2, Eigen::RowMajor>> jacobian(at.jacobian.data());
            if (!std::isfinite(norm) || !jacobian.allFinite()) throw std::domain_error("nonfinite two-density rows or Jacobian");
            const auto lu = jacobian.fullPivLu();
            if (lu.rank() != 2) throw std::domain_error("two-density Jacobian rank");
            const Eigen::Vector2d delta = lu.solve(-Eigen::Vector2d(at.rows[0], at.rows[1]));
            if (record.residual <= record.criterion->value && at.phase.pressure > 0
                && (delta.lpNorm<Eigen::Infinity>() <= policy::EQUILIBRIUM_POLISH_CORRECTION.value
                    || norm <= at.floor || u == shifted_coordinates(u, delta, 1.0))) {
                retain_precision(result, jacobian, norm, at.floor);
                const double error = result.linear_solve_diagnostics->forward_error_estimate;
                auto rank = core::numerical_rank(lu, "log_density");
                const double rt = GAS_CONSTANT_J_PER_MOL_K * at.phase.temperature;
                const double tolerance = c.model->solver_options().value(policy::density);
                const bool pressure_replay = phase_pressure_replay(phase_pressure_sample(at.phase.pure[1 - vapor], rt,
                    1.0 / at.phase.volume[1 - vapor]), rt, at.phase.pressure, tolerance);
                const bool wider_reference = refine && std::numeric_limits<WiderScalar>::digits > std::numeric_limits<double>::digits;
                if (error > policy::TWO_DENSITY_FORWARD_ERROR.value || pressure_replay || wider_reference) {
                    core::ConditioningObservation warning{"two-density saturation", "", "infinity", "inverse action"};
                    warning.controls = {at.phase.temperature};
                    warning.error = error;
                    warning.criterion = policy::TWO_DENSITY_FORWARD_ERROR.name;
                    warning.criterion_value = policy::TWO_DENSITY_FORWARD_ERROR.value;
                    core::observe_conditioning(rank, warning, u);
                    at.phase = refine_two_density(c, std::move(at.phase), u, vapor, result, limits, pressure_replay, wider_reference);
                    retain_endpoint_rows(c, at.phase, c.evaluate_at(at.phase), result, record);
                    if (!(record.residual <= record.criterion->value)) throw std::domain_error("two-density exported rows miss the caller criterion");
                }
                const auto& precision = *result.linear_solve_diagnostics;
                rank.observation.point_kind = "endpoint";
                rank.observation.available = std::isfinite(precision.forward_error_estimate);
                rank.observation.precision_bits = precision.precision_bits;
                rank.observation.condition = precision.condition_estimate;
                rank.observation.error = precision.forward_error_estimate;
                result.last_rank = rank;
                result.rank_records.push_back(std::move(rank));
                break;
            }
            if (!delta.allFinite()) throw std::domain_error("nonfinite two-density direction");
            two_density_iteration(result, limits);
            bool moved = false;
            for (double alpha : {1., .5, .25, .125}) if (improve(shifted_coordinates(u, delta, alpha))) {
                moved = true;
                break;
            }
            if (!moved) throw std::domain_error("two-density rows did not contract");
        }
        record.stop = core::classify(record.residual, *record.criterion, record.floor, {}, false);
        result.requested_tolerance_met = true;
        result.candidate = Candidate::Admitted;
        result.solver_status = "NEWTON_CONVERGED";
        result.constraint_multipliers.assign(c.rows.size(), 0);
        result.message = core::describe(record);
        result = publish_candidate(c, at.phase, std::move(result), scope, limits);
        admit_branch(c, result, scope, limits);
        report_branch_pressures(c, result, limits);
    } catch (const BudgetExhausted& error) {
        result.message = error.what();
        reject_elapsed(result, scope, limits);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(result.first_numerical_failure, error, "two-density attempt");
        result.message = error.what();
        refuse(result);
    }
    record.iterations = result.iterations;
    record.evaluations = result.evaluations;
    scope.finish(record);
    return result;
}

EquilibriumResult solve_saturation(const CompiledSystem& c) { return solve_saturation(c, {}, false); }

EquilibriumResult solve_saturation(const CompiledSystem& c, const std::optional<EquilibriumResult>& start, bool refine) {
    if (!one_component_two_density_eligible(c)) return solve_compiled(c);
    core::Scope scope("solve_saturation");
    EquilibriumAttemptReporting reporting;
    reporting.refine_two_density = refine;
    auto result = continue_compiled(c, start, scope, nullptr, {}, false, structural_result(c, scope),
        {}, {}, {}, false, reporting);
    if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
        core::retain_failure(result.first_numerical_failure, error, "saturation");
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.terminal_numerical_failure = failure->record;
        result.message = error.what();
        refuse(result);
    });
    if (!result.success && !start) result = recover_from_source(c, std::move(result));
    report_branch_pressures(c, result);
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


EquilibriumResult newton_attempt(const CompiledSystem& c, const std::vector<double>& initial,
    const EquilibriumResult& structural, const DriverLimits* limits, std::vector<double>* attempt) {
    core::Scope scope("newton_fast_path");
    auto result = run_driver(c, initial, structural, scope, nullptr, limits, Attempt::Newton);
    if (admit_branch(c, result, scope, limits) && attempt) *attempt = result.coordinates;
    return result;
}


bool recovery_eligible(const CompiledSystem& compiled) {
    if (compiled.ideal) return false;
    const auto& p = compiled.problem;
    const auto components = compiled.model->parameters().component_count();
    return (newton_eligible(compiled) || free_amount_newton_eligible(compiled)) && p.phases[0].kind != p.phases[1].kind
        && !p.source_reference && !p.azeotrope && compiled.model->parameters().site_component.empty()
        && p.phases[0].support.size() == components && p.phases[1].support.size() == components
        && std::all_of(compiled.n_feed.begin(), compiled.n_feed.end(), [](double n) { return n > 0.0; });
}

static bool supplied_two_liquid_split(const CompiledSystem& c) {
    const auto& p = c.problem;
    if (p.phase_calculation != PhaseCalculation::Declared || !p.topology_declared || !c.has_ions
        || c.has_reaction || c.feasibility_cell() || c.unknown_count() != c.rows.size()
        || p.temperature.free || p.pressure.free || !p.temperature.is_positive() || !p.pressure.is_positive()
        || p.phases.size() != 2 || !p.solids.empty() || c.has_caloric_condition() || p.volume_m3
        || p.source_reference || p.prescribed_liquid_composition || p.discovery || p.loading || p.envelope
        || p.critical || p.spinodal || p.azeotrope || p.solver_options.nested_solve) return false;
    const auto& support = p.phases.front().support;
    for (const auto& phase : p.phases)
        if (phase.kind != PhaseKind::Liquid || !phase.is_free() || !phase.declared_composition_guess
            || phase.composition_guess.empty() || phase.support != support) return false;
    const auto positive = std::count_if(c.n_feed.begin(), c.n_feed.end(), [](double n) { return n > 0.0; });
    return support.size() == static_cast<std::size_t>(positive)
        && std::all_of(support.begin(), support.end(), [&](std::size_t i) { return c.n_feed[i] > 0.0; });
}


EquilibriumResult continue_compiled(const CompiledSystem& declared, const std::optional<EquilibriumResult>& start,
    core::Scope& scope, const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm,
    bool recover, const EquilibriumResult& structural, StageWork work, std::optional<std::vector<double>> original,
    std::shared_ptr<const EquilibriumResult>, bool select_endpoint, EquilibriumAttemptReporting reporting) {
    SpinodalWorkspace spinodal;
    const auto& c = declared;
    auto* scan = c.problem.spinodal ? &spinodal : nullptr;
    if (declared.problem.spinodal && start && start->has_state() && start->spinodal && start->belongs_to(*declared.model)
        && start->declaration && start->declaration->spinodal && valid_previous_phase(*start, 0, declared.component_count())
        && declaration_difference(*start->declaration, declared.problem).empty()) {
        try {
            spinodal_corrector(c, limits, start->molar_densities[0], &start->spinodal->search, spinodal);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            return spinodal_search_failure(structural, error.what(), *spinodal.diagnostics);
        }
    }
    const bool reduced = one_component_two_density_eligible(c);
    const bool pure_source = reduced && start && start->success && limits && limits->recovery;
    const bool prescribed = c.problem.prescribed_liquid_composition.has_value();
    const bool density_start = start && reduced && reporting.refine_two_density && start->success
        && start->belongs_to(*c.model) && start->molar_densities.size() == 2;
    const bool use_previous = start && (pure_source || density_start || usable_start(c, *start));
    StageState stages{std::move(work), {}};
    auto seeded = start || original || warm ? std::nullopt : zero_pinned_liquid_start(c, scope, limits, stages.work);
    if (!seeded && !start && !original) seeded = speciated_start(c, limits, stages.work, true);
    if (prescribed && use_previous) seeded = start_point(c, *start, c.generic_point());

    auto result = structural;
    const auto selected = [&](EquilibriumResult endpoint, const DriverLimits* remaining) {
        return select_endpoint ? refine_selected_endpoint(c, std::move(endpoint), scope, remaining) : std::move(endpoint);
    };
    const auto origin = original ? StartOrigin::Coordinates : (start || warm) ? StartOrigin::PreviousResult
        : select_endpoint && recover && !c.problem.solver_options.nested_solve && !scope.nested("solve_equilibrium")
        ? StartOrigin::PublicDeclaration : StartOrigin::Internal;
    bool branch_refused = false;
    for (bool preferred = seeded.has_value(); !core::CalculationWork::stop_at("next start"); preferred = false) {
        std::vector<double> initial;
        try {
            if (original) initial = *original;
            else if (preferred) initial = std::move(*seeded);
            else {
                if (use_previous && !prescribed) initial = c.generic_point();
                else if (start && start->phase_count == c.problem.phases.size() && !prescribed) {
                    auto cold = c;
                    for (std::size_t p = 0; p < start->phase_count; ++p)
                        if (valid_previous_phase(*start, p, c.component_count()))
                            cold.problem.phases[p].declared_composition_guess = false;
                    initial = boundary_start(cold, !valid_previous_phase(*start, 0, c.component_count()), limits, &stages.work, {}, false, scan);
                } else initial = boundary_start(c, true, limits, &stages.work, {}, false, scan);
                if (density_start) {
                    const double coefficient = c.model->packing_fraction_coefficient(c.seed_temperature(), {1.0});
                    for (std::size_t p = 0; p < c.shape.size(); ++p)
                        initial[c.shape[p].volume] = std::log(coefficient * start->molar_densities[p]);
                    initial[c.primal_size - 1] = *start->pressure;
                } else if (start && !prescribed) initial = start_point(c, *start, std::move(initial));
                if (pure_source) {
                    const auto& model = *c.model;
                    const double shift = std::log(model.packing_fraction_coefficient(c.seed_temperature(), {1.0})
                        / model.packing_fraction_coefficient(*start->temperature, {1.0}));
                    for (const auto& phase : c.shape) initial[phase.volume] += shift;
                }
            }
        } catch (const BudgetExhausted& error) {
            result.message = error.what();
            reject_elapsed(result, scope, limits);
            return stages.finish(std::move(result));
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            core::retain_failure(result.first_numerical_failure, error, "solve initialization");
            if (spinodal.diagnostics)
                result = spinodal_search_failure(std::move(result), error.what(), *spinodal.diagnostics);
            else {
                result.message = error.what();
                result.failure = std::current_exception();
            }
            return stages.finish(std::move(result));
        }
        if (!original && (reduced || newton_eligible(c)
            || (!warm && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE") && free_amount_newton_eligible(c)))) {
            auto fast = reduced ? one_component_two_density_attempt(c, initial, structural, scope, limits, reporting.refine_two_density)
                : newton_attempt(c, initial, structural, limits);
            if (fast.success) return selected(stages.finish(std::move(fast)), limits);
            stages.add(fast);
        }
        if (select_endpoint && recover && !original && !start && !warm && !limits && !seeded
            && !core::CalculationWork::active_limit() && !scope.nested("solve_equilibrium")
            && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE") && supplied_two_liquid_split(c)) {
            core::Scope handoff("electrolyte_liquid_split");
            // Three Ipopt steps reach the existing exact polish on the qualified supplied splits.
            auto fast = run_ipopt_or_newton(c, initial, structural, handoff, nullptr, nullptr,
                Attempt::Cold, {}, false, false, reporting, 3);
            if (fast.requested_tolerance_met.value_or(false) && admit_branch(c, fast, handoff, nullptr)) {
                fast.solver_status = "NEWTON_CONVERGED";
                auto accepted = stages.finish(std::move(fast));
                scope.finish(accepted.convergence);
                return accepted;
            }
            stages.add(fast);
        }
        result = run_driver(c, std::move(initial), structural, scope, nullptr, limits, Attempt::Cold, warm, false, false, Retry::None, reporting, scan, origin);
        if (result.success) {
            if (admit_branch(c, result, scope, limits, scan, origin)) break;
            branch_refused = result.retry != Retry::Source;
        }
        if (!preferred || original) break;
        stages.add(result);
        result = structural;
    }
    result = stages.finish(std::move(result));
    if (result.failure || branch_refused) return result;

    const bool physical = result.retry == Retry::PhysicalAmounts;
    const auto disappeared = result.topology_event == TopologyEvent::PhaseDisappeared ? result.topology_phase : std::nullopt;
    auto primary = physical && disappeared ? std::make_optional(result) : std::nullopt;
    auto vanished = result.vanished_composition;
    const bool warm_disappearance = result.success && start && select_endpoint && !limits && !vanished.empty();
    std::vector<double> retry_point;
    result = recover_physical_amounts(c, std::move(result), physical, scope, original ? &*original : nullptr,
        limits, &retry_point, true, nullptr, 0, nullptr, Work::Accumulated, reporting);
    if (result.success && !warm_disappearance) return selected(std::move(result), limits);
    const auto allowance = [&] {
        const auto max = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
        return DriverLimits::recovery_allowance(limits ? limits->deadline : std::chrono::steady_clock::time_point::max(),
            limits ? std::min(max, limits->iterations - std::min(limits->iterations, limits->consumed)) : max);
    };
    const auto retry_phase = result.topology_event == TopologyEvent::PhaseDisappeared ? result.topology_phase : std::nullopt;
    const auto can_test = [&](std::size_t phase) {
        return recover || (physical && select_endpoint && start && !limits && reservoir_applicable(c, phase));
    };
    auto phase = disappeared && can_test(*disappeared) ? disappeared : retry_phase;
    const bool fixed_split = c.problem.phases.size() == 2 && !c.free_intensive_count && c.solids.empty()
        && !c.model->parameters().ideal_gas;
    if (!phase && fixed_split && c.has_reaction) {
        const bool unresolved_amount = recover && physical && !result.success && !retry_point.empty()
            && result.convergence.stop == core::Stop::budget_exhausted;
        if (warm_disappearance || unresolved_amount) {
            const auto at = unresolved_amount ? check_topology(c, retry_point) : TopologyCheck{};
            for (std::size_t p = 0; p < c.problem.phases.size(); ++p) {
                if (!reservoir_applicable(c, p)) continue;
                // The failed solve's residual exceeds the scale of the remaining liquid.
                // Use its composition as a trial seed and require an independent Gibbs witness.
                if (unresolved_amount && !(at.amounts[p] <= c.feed_total * result.convergence.residual)) continue;
                phase = p;
                if (unresolved_amount) vanished = at.compositions[p];
                break;
            }
        }
    }
    const auto test_vanished = [&](std::size_t phase_index) {
        const auto probe = allowance();
        auto first = result.first_numerical_failure;
        auto report = vanished_phase_stability(c, phase_index, probe,
            !disappeared || phase_index == disappeared ? vanished : std::vector<double>{}, result);
        core::retain_first(first, report.first_numerical_failure);
        core::retain_first(first, result.first_numerical_failure);
        const bool restore = !result.success && primary && phase_index == disappeared
            && phase_index != retry_phase && report.no_descent_in_trial_set;
        if (restore) {
            primary->iterations = result.iterations;
            primary->evaluations = result.evaluations;
            primary->hessian_calls = result.hessian_calls;
            primary->limit_record = std::move(result.limit_record);
            StageWork::publish_observations(result, *primary);
            primary->message += "; physical-mol retry: " + result.message;
            result = std::move(*primary);
        }
        result.first_numerical_failure = std::move(first);
        if (limits) limits->consumed += probe.consumed;
        const auto& work = report.work;
        result.iterations += static_cast<std::size_t>(work.at("iterations"));
        result.evaluations += static_cast<std::size_t>(work.at("evaluations"));
        result.hessian_calls += static_cast<std::size_t>(work.at("hessian_calls"));
        const bool selected = result.success || restore || !retry_phase || phase_index == retry_phase;
        result.message += selected ? "; " + report.message
            : "; trial search for " + c.problem.phases[phase_index].name + ": " + report.message;
        if (selected) result.vanished_phase_stability = std::make_shared<const StabilityReport>(std::move(report));
        return selected;
    };
    if (phase && c.problem.phases.size() > 1 && !c.free_intensive_count && !c.model->parameters().ideal_gas
        && c.solids.empty() && (can_test(*phase) || result.success)) {
        if (!test_vanished(*phase) && retry_phase && can_test(*retry_phase)) test_vanished(*retry_phase);
        return result;
    }
    if (result.success || !recover || reduced || result.retry != Retry::Source || !recovery_eligible(c)
        || (limits && (limits->expired() || limits->iterations_spent()))) return result;
    auto budget = allowance();
    if (result.topology_event == TopologyEvent::PhasesCoalesced && !c.free_intensive_count
        && !c.model->parameters().ideal_gas && c.solids.empty()) {
        result.recovery_stability = std::make_shared<const StabilityReport>(recovery_stability(c, budget));
        result.message += "; " + result.recovery_stability->message;
        if (result.recovery_stability->no_descent_in_trial_set) {
            result.message += "; recovery not run";
            if (limits) limits->consumed += budget.consumed;
            auto work = result.recovery_stability->work;
            result.iterations += static_cast<std::size_t>(work["iterations"] + work["trial_tangent_plane_iterations"]);
            result.evaluations += static_cast<std::size_t>(work["evaluations"] + work["trial_tangent_plane_evaluations"]);
            result.hessian_calls += static_cast<std::size_t>(work["hessian_calls"] + work["trial_tangent_plane_hessian_evaluations"]);
            return result;
        }
    }
    auto recovered = selected(recover_from_source(c, budget), &budget);
    if (limits) limits->consumed += budget.consumed;
    StageState history;
    history.add(result);
    if (recovered.success) {
        recovered.message += "; recovered after: " + result.message;
        recovered.recovery_stability = std::move(result.recovery_stability);
        result = std::move(recovered);
    } else {
        core::retain_first(result.first_numerical_failure, recovered.first_numerical_failure);
        result.message += "; recovery: " + recovered.message;
    }
    result.iterations = budget.consumed;
    result.evaluations = budget.evaluations;
    result.hessian_calls = budget.hessian_calls;
    return history.finish(std::move(result));
}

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


static EquilibriumResult recover_critical(const CompiledSystem& c, EquilibriumResult original, core::Scope& scope) {
    auto budget = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), policy::EQUILIBRIUM_RECOVERY_WORK.value);
    const auto agree = [](Quantity quantity, double x, double y, const NumericalEstimate& a, const NumericalEstimate& b) {
        return a.resolved && b.resolved && compare_equilibrium_quantity(quantity, x, y, 0, a, b, {}, ComparisonMode::EstimatedError).judgment != "failed";
    };
    auto search = std::make_shared<CriticalSearch>();
    search->seeds.push_back({c.seed_temperature(), c.problem.critical->density_guess_mol_per_m3});
    search->results.push_back(original);
    search->added_work.push_back({0, 0, 0});
    const auto seeds = critical_seed_scales(*c.model);
    search->scheduled = seeds.size();
    bool comparable = true;
    for (const auto& seed : seeds) {
        if (budget.expired() || budget.caps_spent()) break;
        auto declaration = c.problem;
        declaration.temperature = FreeValue::variable(seed[0]);
        declaration.critical->mode_guess.clear();
        auto& result = search->results.emplace_back();
        double rho = NAN;
        try {
            rho = seed[1] / c.model->packing_fraction_coefficient(seed[0], c.feed_composition);
            declaration.critical->density_guess_mol_per_m3 = rho;
            const auto cell = compile_problem(*c.model, declaration);
            result = try_solve_compiled(cell, {}, &scope, &budget);
            core::retain_first(original.first_numerical_failure, result.first_numerical_failure);
            if (result.has_state() && budget.spend(budget.evaluations, budget.evaluation_cap))
                result.numerical_estimates = equilibrium_numerical_estimates(cell, result);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            core::retain_failure(result.first_numerical_failure, error, "critical start");
            result.message += "; critical start: " + std::string(error.what());
        }
        search->seeds.push_back({seed[0], rho});
        search->added_work.push_back({budget.consumed, budget.evaluations, budget.hessian_calls});
        if (!result.has_state()) continue;
        const auto& estimate = result.numerical_estimates;
        if (!estimate || !estimate->cause.empty() || !estimate->temperature.resolved || !estimate->pressure.resolved
            || estimate->densities.empty() || !estimate->densities[0].resolved) {
            comparable = false;
            break;
        }
        if (!search->selected) search->selected = search->results.size() - 1;
        else {
            const auto& selected = search->results[*search->selected];
            const auto& a = *selected.numerical_estimates;
            comparable = agree(Quantity::Linear, *selected.temperature, *result.temperature, a.temperature, estimate->temperature)
                && agree(Quantity::Linear, *selected.pressure, *result.pressure, a.pressure, estimate->pressure)
                && agree(Quantity::Positive, selected.molar_densities[0], result.molar_densities[0], a.densities[0], estimate->densities[0]);
            if (!comparable) break;
        }
    }
    search->budget_exhausted = budget.expired() || budget.caps_spent();
    if (!comparable) search->selected.reset();
    StageState stages;
    stages.add(original);
    auto result = search->selected ? search->results[*search->selected] : std::move(original);
    result.iterations = budget.consumed;
    result.evaluations = budget.evaluations;
    result.hessian_calls = budget.hessian_calls;
    if (!search->selected) refuse(result);
    result.message += search->selected ? "; finite critical start search" : "; critical starts unresolved or no admitted candidate";
    result.critical_search = std::move(search);
    return stages.finish(std::move(result));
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
    if (compiled.ideal) return run_driver(compiled, compiled.generic_point(), structural, scope, nullptr, limits);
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
    if (pure_recovery || (automatic_recovery && compiled.has_reaction && result.source_recovery_requested())) {
        if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
            core::retain_failure(result.first_numerical_failure, error, "saturation initialization");
            if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.terminal_numerical_failure = failure->record;
            refuse(result);
            if (!result.last_full_evaluation) result.convergence.residual = std::numeric_limits<double>::quiet_NaN();
        });
        result = recover_from_source(compiled, std::move(result));
    }
    report_branch_pressures(compiled, result, limits);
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


namespace {
std::vector<double> ordered_seed(const CompiledSystem& c, const EquilibriumStart& seed, const DriverLimits& work, StageWork& stages, SpinodalWorkspace* spinodal) {
    const auto require = [](bool ok, const std::string& field) {
        if (!ok) throw std::domain_error("invalid declared seed: " + field);
    };
    const auto& problem = c.problem;
    const auto phases = problem.phases.size();
    auto point = seed.coordinates;
    if (!point.empty() || seed.previous) {
        require(seed.compositions.empty() && seed.packing_fractions.empty() && seed.amounts.empty()
            && !seed.temperature && !seed.pressure && (!seed.previous || point.empty()),
            "coordinates or a previous state exclude every other seed field");
        if (seed.previous) {
            require(seed.previous->has_state(), "previous state has no solved state");
            point = seed.previous->coordinates;
        }
    } else {
        require(seed.compositions.empty() || seed.compositions.size() == phases, "compositions: one entry per declared phase");
        require(seed.packing_fractions.empty() || seed.packing_fractions.size() == phases, "packing_fractions: one entry per declared phase");
        require(seed.amounts.empty() || seed.amounts.size() == phases, "amounts: one entry per declared phase");
        auto seeded = c;
        if (seed.temperature) {
            require(problem.temperature.free, "temperature seed on a fixed temperature");
            seeded.problem.temperature = FreeValue::variable(*seed.temperature);
        }
        if (seed.pressure) {
            require(problem.pressure.free, "pressure seed on a fixed pressure");
            seeded.problem.pressure = FreeValue::variable(*seed.pressure);
        }
        std::vector<bool> compositions(phases), packings(phases);
        bool complete = (!seed.amounts.empty() || phases == c.pinned_count)
            && (seed.temperature || !problem.temperature.free) && (seed.pressure || !problem.pressure.free);
        for (std::size_t p = 0; p < phases; ++p) {
            auto& phase = seeded.problem.phases[p];
            compositions[p] = !seed.compositions.empty() && !seed.compositions[p].empty();
            packings[p] = !seed.packing_fractions.empty() && seed.packing_fractions[p].has_value();
            if (compositions[p]) {
                require(seed.compositions[p].size() == c.declared_supports[p].size()
                    && std::all_of(seed.compositions[p].begin(), seed.compositions[p].end(), [](double x) { return x >= 0 && x <= 1; }),
                    "composition for phase " + phase.name + ": one fraction in [0, 1] per declared species");
                phase.composition_guess = seed.compositions[p];
                phase.declared_composition_guess = false;
                restrict_composition_guess(phase, c.declared_supports[p]);
            }
            require(!c.model->parameters().ideal_gas || !packings[p], "ideal-gas packing seeds are undefined");
            if (packings[p]) phase.packing_guess = seed.packing_fractions[p];
            require(phase.composition_guess.empty() || (phase.composition_guess.size() == phase.support.size()
                && std::all_of(phase.composition_guess.begin(), phase.composition_guess.end(), [](double x) { return x > 0 && x <= 1; })),
                "composition for phase " + phase.name + " is outside the admitted range");
            require(!phase.packing_guess || admitted_packing_fraction(*phase.packing_guess),
                "packing for phase " + phase.name + " is outside the admitted range");
            if (!seed.amounts.empty()) require(std::isfinite(seed.amounts[p]) && seed.amounts[p] >= 0
                && (!phase.is_pinned() || seed.amounts[p] == c.phase_amount(phase)), "amount for phase " + phase.name + " conflicts with its domain or pin");
            complete = complete && compositions[p] && packings[p];
        }
        work.check("elapsed work budget exhausted in initialization");
        const bool speciate = std::none_of(compositions.begin(), compositions.end(), [](bool supplied) { return supplied; });
        auto chemistry = !complete && speciate ? speciated_start(seeded, &work, stages) : std::nullopt;
        point = complete ? seeded.generic_point() : chemistry ? std::move(*chemistry)
            : boundary_start(seeded, speciate, &work, &stages, packings, false, spinodal);
        for (std::size_t p = 0; p < phases; ++p) {
            const auto& shape = c.shape[p];
            if (compositions[p]) for (std::size_t j = 0; j < shape.x.size(); ++j)
                point[shape.x[j]] = std::log(seeded.problem.phases[p].composition_guess[j]);
            if (shape.amount && !seed.amounts.empty()) point[*shape.amount] = seed.amounts[p];
            if (packings[p]) point[shape.volume] = std::log(*seed.packing_fractions[p]);
        }
        auto intensive = c.primal_size - c.free_intensive_count;
        if (problem.temperature.free) {
            if (seed.temperature) point[intensive] = *seed.temperature;
            ++intensive;
        }
        if (seed.pressure) point[intensive] = *seed.pressure;
    }
    require(point.size() == c.unknown_count() && all_numeric(point), "coordinates: one finite value per unknown");
    for (const auto& phase : c.shape) {
        for (auto i : phase.x) require(std::exp(point[i]) > 0.0, "composition coordinate is not positive");
        if (phase.amount) require(point[*phase.amount] >= 0.0, "negative phase amount");
        const double eta = std::exp(point[phase.volume]);
        require(c.model->parameters().ideal_gas ? std::isfinite(eta) && eta > 0 : admitted_packing_fraction(eta),
            "packing coordinate is outside the admitted range");
    }
    for (auto i = c.primal_size - c.free_intensive_count; i < c.primal_size; ++i)
        require(point[i] > 0, "free temperature or pressure is not positive");
    return point;
}
} // namespace

namespace {
using WorkClock = std::chrono::steady_clock;
auto deadline_at(WorkClock::time_point origin, const std::optional<double>& seconds) {
    if (seconds && (!std::isfinite(*seconds) || *seconds < 0)) throw std::invalid_argument("work seconds must be finite and nonnegative");
    if (!seconds || *seconds >= std::chrono::duration<double>(WorkClock::time_point::max() - origin).count())
        return WorkClock::time_point::max();
    return origin + std::chrono::duration_cast<WorkClock::duration>(std::chrono::duration<double>(*seconds));
}

// Follow a slope minimum in packing coordinates across two connected temperature cuts.
std::optional<std::array<double, 2>> vanished_loop(const DensityDiagnosticPoint& down,
    const DensityDiagnosticPoint& up, const DensityPathologyIsotherm& upper) {
    const auto& diagnostics = upper.diagnostics;
    for (const auto& loop : diagnostics.loop_pairs) {
        if (diagnostics.spinodals[loop.downward_fold].packing_fraction <= up.packing_fraction &&
            diagnostics.spinodals[loop.upward_fold].packing_fraction >= down.packing_fraction) return {};
    }
    const DensityDiagnosticPoint* left = nullptr;
    for (const auto& point : diagnostics.samples) {
        if (!point.declared) continue;
        if (left && point.linked && left->mechanical_sign > 0 && point.mechanical_sign > 0 &&
            left->pressure_density_curvature < 0 && point.pressure_density_curvature > 0 &&
            left->packing_fraction <= up.packing_fraction && point.packing_fraction >= down.packing_fraction)
            return std::array{std::min(down.packing_fraction, left->packing_fraction),
                              std::max(up.packing_fraction, point.packing_fraction)};
        left = &point;
    }
    return {};
}
} // namespace

DensityPathologyReport density_pathology_report(const HelmholtzModel& model, const std::vector<double>& temperature_nodes,
    double pressure, const DensityDiagnosticRequest& density_request, const EquilibriumWorkLimits& limits) {
    core::Scope scope("density_pathology_report");
    if (model.parameters().component_count() != 1)
        throw std::invalid_argument("density pathology report requires a pure model");
    if (!std::isfinite(pressure) || pressure <= 0 || temperature_nodes.size() < 2)
        throw std::invalid_argument("density pathology report requires a positive pressure and at least two temperature nodes");
    double previous = 0.0;
    for (const double t : temperature_nodes) {
        if (!std::isfinite(t) || t <= previous)
            throw std::invalid_argument("density pathology temperatures must be positive and strictly increasing");
        previous = t;
    }
    deadline_at(WorkClock::now(), limits.seconds);
    deadline_at(WorkClock::now(), limits.attempt_seconds);
    DensityPathologyReport report{pressure, {}, {}, false, false, false, {}};
    for (const auto t : temperature_nodes) {
        auto request = density_request;
        if (request.nodes.empty()) request.nodes = model.density_pathology_nodes(t);
        auto& cut = report.isotherms.emplace_back(DensityPathologyIsotherm{t, model.density_diagnostics(t, pressure, {1.0}, request)});
        report.partial |= cut.diagnostics.coverage == DensityDiagnosticCoverage::Incomplete;
        report.additional_dense_loop |= std::any_of(cut.loop_pairs().begin(), cut.loop_pairs().end(),
            [](const auto& pair) { return pair.kind == DensityLoopKind::Secondary; });
    }
    const auto deadline = deadline_at(WorkClock::now(), limits.seconds);
    std::size_t attempts = 0, iterations = 0;
    for (std::size_t i = 1; i < report.isotherms.size(); ++i) {
        const auto& lower = report.isotherms[i - 1];
        const auto& upper = report.isotherms[i];
        if (lower.diagnostics.coverage == DensityDiagnosticCoverage::Incomplete ||
            upper.diagnostics.coverage == DensityDiagnosticCoverage::Incomplete) continue;
        for (const auto& pair : lower.loop_pairs()) {
            const auto& down = lower.diagnostics.spinodals[pair.downward_fold];
            const auto& up = lower.diagnostics.spinodals[pair.upward_fold];
            const auto neighborhood = vanished_loop(down, up, upper);
            if (!neighborhood) continue;
            auto& candidate = report.critical_candidates.emplace_back(DensityPathologyCriticalCandidate{
                {lower.temperature_k, upper.temperature_k}, {pair.downward_fold, pair.upward_fold}, {}, false, {}});
            const auto remaining = limits.iterations ? *limits.iterations - std::min(*limits.iterations, iterations)
                                                    : std::numeric_limits<std::size_t>::max();
            DriverLimits work{std::min(limits.attempt_iterations.value_or(policy::EQUILIBRIUM_MAX_ITERATIONS.value), remaining),
                std::min(deadline, deadline_at(WorkClock::now(), limits.attempt_seconds))};
            if ((limits.attempts && attempts >= *limits.attempts) || !work.iterations || work.expired()) {
                candidate.cause = "critical work budget exhausted";
                report.partial = true;
                continue;
            }
            ++attempts;
            const double t = (lower.temperature_k + upper.temperature_k) / 2;
            const double p = (down.pressure + up.pressure) / 2;
            EquilibriumProblem request;
            request.temperature = FreeValue::variable(t);
            request.pressure = FreeValue::variable(p > 0 ? p : pressure);
            request.feed.values = {1.0};
            request.phases.resize(1);
            request.phases[0].name = "F";
            request.critical.emplace();
            auto& result = candidate.result.emplace();
            try {
                request.critical->density_guess_mol_per_m3 = (down.packing_fraction + up.packing_fraction) /
                    (2 * model.packing_fraction_coefficient(t, {1.0}));
                const auto compiled = compile_problem(model, request);
                result = try_solve_compiled(compiled, {}, &scope, &work, {}, false);
                if (result.failure) std::rethrow_exception(result.failure);
                if (result.has_state() && result.requested_tolerance_met.value_or(false) && result.critical &&
                    result.convergence.stop == core::Stop::converged &&
                    !result.critical->eigenvalues.empty() &&
                    std::abs(result.critical->eigenvalues.front()) <= result.critical->zero_band) {
                    work.check();
                    result.numerical_estimates = equilibrium_numerical_estimates(compiled, result, nullptr, true);
                    const auto& estimate = *result.numerical_estimates;
                    const auto tc = *result.temperature, rho = result.molar_densities.front();
                    const double coefficient = model.packing_fraction_coefficient(tc, {1.0});
                    if (estimate.cause.empty() && estimate.temperature.resolved && !estimate.densities.empty() &&
                        estimate.densities[0].resolved) {
                        const auto dt = estimate.temperature.absolute, drho = estimate.densities[0].absolute;
                        candidate.confirmed = lower.temperature_k < tc - dt && tc + dt < upper.temperature_k &&
                            (*neighborhood)[0] < (rho - drho) * coefficient &&
                            (rho + drho) * coefficient < (*neighborhood)[1];
                    }
                    if (!candidate.confirmed) candidate.cause = "critical temperature, packing neighborhood or uncertainty unresolved";
                } else candidate.cause = result.message;
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(result.first_numerical_failure, error, "density pathology critical");
                candidate.cause = error.what();
            }
            iterations += work.consumed;
            report.partial |= !candidate.confirmed;
        }
    }
    const auto distinct = [](const EquilibriumResult& a, const EquilibriumResult& b) {
        const auto& ae = *a.numerical_estimates;
        const auto& be = *b.numerical_estimates;
        return compare_equilibrium_quantity(Quantity::Linear, *a.temperature, *b.temperature, 0, ae.temperature,
            be.temperature, {}, ComparisonMode::EstimatedError).judgment == "failed" ||
            compare_equilibrium_quantity(Quantity::Positive, a.molar_densities.front(), b.molar_densities.front(), 0,
                ae.densities.front(), be.densities.front(), {}, ComparisonMode::EstimatedError).judgment == "failed";
    };
    for (auto a = report.critical_candidates.begin(); a != report.critical_candidates.end(); ++a)
        if (a->confirmed)
            report.multiple_critical_points |= std::any_of(std::next(a), report.critical_candidates.end(),
                [&](const auto& b) { return b.confirmed && distinct(*a->result, *b.result); });
    report.stop = report.partial ? "partial" : "completed_declared_scan";
    return report;
}

EquilibriumStartsResult solve_equilibrium_starts(const HelmholtzModel& model, const EquilibriumProblem& problem,
    const std::vector<EquilibriumStart>& starts, const EquilibriumWorkLimits& limits) {
    using Clock = WorkClock;
    const auto now = Clock::now();
    const auto deadline = deadline_at(now, limits.seconds);
    deadline_at(now, limits.attempt_seconds);
    EquilibriumStartsResult out;
    out.results.resize(starts.size());
    out.causes.assign(starts.size(), "unattempted");
    out.attempt_seconds.resize(starts.size());
    const auto exhausted = [&] { return Clock::now() >= deadline || (limits.iterations && out.iterations >= *limits.iterations); };
    std::optional<std::size_t> floor_limited;
    if (!exhausted()) {
        const auto c = compile_problem(model, problem);
        const auto declaration = c.declaration();
        SpinodalWorkspace spinodal;
        auto* scan = c.problem.spinodal ? &spinodal : nullptr;
        for (const auto& seed : starts) if (seed.previous) {
            const auto& old = *seed.previous;
            if (!old.declaration || !old.belongs_to(model)) throw std::invalid_argument("previous start model/parameters or declaration differs");
            if (const auto reason = declared_state_difference(*old.declaration, declaration); !reason.empty())
                throw std::invalid_argument("previous start: " + reason);
        }
        for (std::size_t i = 0; i < starts.size(); ++i) {
            if (exhausted() || (limits.attempts && i >= *limits.attempts)) {
                out.budget_exhausted = true;
                break;
            }
            const auto begun = Clock::now();
            DriverLimits work{std::min(limits.attempt_iterations.value_or(policy::EQUILIBRIUM_MAX_ITERATIONS.value),
                limits.iterations ? *limits.iterations - out.iterations : std::numeric_limits<std::size_t>::max()),
                std::min(deadline, deadline_at(begun, limits.attempt_seconds))};
            if (!work.iterations || work.expired()) {
                out.causes[i] = "attempt budget exhausted";
                continue;
            }
            core::Scope scope("equilibrium_start_attempt");
            StageState stages;
            auto& result = out.results[i];
            try {
                auto point = ordered_seed(c, starts[i], work, stages.work, scan);
                if (work.iterations_spent()) throw BudgetExhausted("iteration budget exhausted by the seed solves");
                result = structural_result(c, scope);
                if (c.feasible) {
                    if (one_component_two_density_eligible(c)) {
                        auto reduced = one_component_two_density_attempt(c, point, *result, scope, &work);
                        if (reduced.success) *result = std::move(reduced);
                        else stages.add(reduced);
                    }
                    if (!result->success) {
                        *result = run_driver(c, std::move(point), *result, scope, nullptr, &work,
                            Attempt::Cold, {}, false, false, Retry::PhysicalAmounts, {}, scan, StartOrigin::Ordered);
                        if (result->failure) std::rethrow_exception(result->failure);
                        admit_branch(c, *result, scope, &work, scan);
                    }
                }
                work.check("elapsed work budget exhausted in admission");
                report_branch_pressures(c, *result, &work);
                out.causes[i] = result->message;
                if (result->success) {
                    if (result->requested_tolerance_met.value_or(false)) out.selected = i;
                    else if (!floor_limited) floor_limited = i;
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                out.causes[i] = std::string(result ? "driver/post-driver: " : "initialization: ") + error.what();
                if (result) {
                    result->message = out.causes[i];
                    if (dynamic_cast<const BudgetExhausted*>(&error)) reject_elapsed(*result, scope, &work);
                    else refuse(*result);
                }
            }
            if (result) *result = stages.finish(std::move(*result));
            out.iterations += work.consumed;
            out.attempt_seconds[i] = std::chrono::duration<double>(Clock::now() - begun).count();
            if (out.selected) break;
        }
    }
    out.budget_exhausted |= !out.selected && exhausted();
    if (!out.selected) out.selected = floor_limited;
    out.seconds = std::chrono::duration<double>(Clock::now() - now).count();
    if (limits.seconds) out.overrun_seconds = std::max(0.0, out.seconds - *limits.seconds);
    if (limits.attempt_seconds) for (const auto seconds : out.attempt_seconds)
        out.overrun_seconds = std::max(out.overrun_seconds, seconds - *limits.attempt_seconds);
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
    const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm, SpinodalWorkspace* spinodal
) {
    core::Scope scope("solve_equilibrium");
    EquilibriumResult result = structural_result(compiled, scope);
    if (!compiled.feasible) return result;
    if (coordinates.size() != compiled.unknown_count() || !all_numeric(coordinates))
        throw std::invalid_argument("continuation coordinates do not match the compiled layout");
    return run_driver(compiled, coordinates, std::move(result), scope, attempt, limits, Attempt::Cold, std::move(warm),
        true, false, Retry::PhysicalAmounts, {}, spinodal, StartOrigin::Coordinates);
}

}  // namespace epcsaft::equilibrium
