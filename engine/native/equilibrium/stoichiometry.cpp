#include "equilibrium/stoichiometry.hpp"
#include "core/linear_error.hpp"

#include "core/declared.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"
#include "properties/thermochemistry.hpp"

#include <Highs.h>

#include <Eigen/LU>
#include <Eigen/SVD>

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>

// Instantiated once in equilibrium/singular_value_decompositions.cpp.
extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;
extern template class Eigen::BDCSVD<Eigen::MatrixXd>;

namespace epcsaft::equilibrium {
namespace {

void require_nonnegative(const std::vector<double>& values, const char* name) {
    if (values.empty() || !std::all_of(values.begin(), values.end(), [](double value) {
            return std::isfinite(value) && value >= 0.0;
        })) {
        throw std::invalid_argument(std::string("invalid ") + name);
    }
}

void require_positive(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::invalid_argument(std::string(name) + " must be positive");
    }
}

// A fraction feed is admitted within the composition policy and never renormalized.
void require_unit_sum(const std::vector<double>& values, const char* name) {
    if (!(std::abs(sum(values) - 1.0) <= policy::COMPOSITION_SUM_TOLERANCE.value)) {
        throw std::invalid_argument(std::string(name) + " must sum to one");
    }
}

// Callers validate the set first (validate_reaction_set).
Eigen::MatrixXd reaction_matrix(
    std::size_t components, const std::vector<ReactionSpec>& reactions
) {
    Eigen::MatrixXd matrix(
        static_cast<Eigen::Index>(reactions.size()), static_cast<Eigen::Index>(components)
    );
    for (std::size_t row = 0; row < reactions.size(); ++row) {
        const auto& values = reactions[row].stoichiometry;
        matrix.row(static_cast<Eigen::Index>(row)) = Eigen::Map<const Eigen::VectorXd>(
            values.data(), static_cast<Eigen::Index>(components)).transpose();
    }
    return matrix;
}

using StoichiometricFactor = Eigen::JacobiSVD<Eigen::MatrixXd>;

core::NumericalRank reaction_basis_rank(const StoichiometricFactor& factor) {
    const auto& values = factor.singularValues();
    const double cutoff = std::numeric_limits<double>::epsilon() * std::max(factor.rows(), factor.cols())
        * std::max(1.0, values.size() ? values[0] : 0.0);
    return {"reaction_stoichiometry_absolute_svd", std::size_t(factor.cols()),
        std::size_t((values.array() > cutoff).count()), cutoff};
}

Eigen::Index numerical_rank(const Eigen::MatrixXd& matrix) {
    if (!matrix.size()) return 0;
    return reaction_basis_rank(matrix.jacobiSvd()).rank;
}

std::vector<double> admit_feed(const FeedSpec& feed, std::size_t width) {
    if (feed.values.size() != width) throw std::invalid_argument("feed size does not match components");
    require_nonnegative(feed.values, "feed");
    if (feed.kind == FeedKind::MoleFractions) require_unit_sum(feed.values, "mole fractions");
    if (feed.kind == FeedKind::MassFractions) require_unit_sum(feed.values, "mass fractions");
    return feed.values;
}

}  // namespace

void admit_snapshot(const PhaseSnapshot& phase, const std::vector<int>& z, const Parameters* parameters) {
    require_positive(phase.temperature, "temperature");
    require_positive(phase.pressure, "pressure");
    if (phase.amount_mol) require_positive(*phase.amount_mol, "phase amount");
    const auto& x = phase.mole_fractions;
    if (x.size() != z.size()) throw std::invalid_argument("snapshot composition size");
    require_nonnegative(x, "snapshot composition");
    require_unit_sum(x, "snapshot composition");
    if (std::abs(std::inner_product(x.begin(), x.end(), z.begin(), 0.0)) > policy::COMPOSITION_SUM_TOLERANCE.value)
        throw std::invalid_argument("non-electroneutral snapshot");
    PhaseSpec spec;
    spec.name = "snapshot";
    spec.kind = phase.kind;
    spec.support_declared = phase.support.has_value();
    if (phase.support) spec.support = *phase.support;
    std::vector<std::size_t> indices(z.size());
    std::iota(indices.begin(), indices.end(), 0);
    const auto support = resolve_support(spec, indices, z, parameters);
    for (auto i : indices) if (x[i] > 0 && !std::binary_search(support.begin(), support.end(), i))
        throw std::invalid_argument("occupied species outside snapshot support");
}

std::vector<double> reconstruct_conserved_functional(std::vector<double> candidate,
    const std::vector<ReactionSpec>& reactions) {
    const auto conserved = [&](const auto& row) {
        return std::all_of(reactions.begin(), reactions.end(),
            [&](const auto& reaction) { return exact_zero_dot(row, reaction.stoichiometry); });
    };
    if (conserved(candidate)) return candidate;
    double largest = 0.0, scale = std::numeric_limits<double>::infinity();
    for (double value : candidate) largest = std::max(largest, std::abs(value));
    // Rounding proposes a rational functional; exact original stoichiometry alone admits it.
    for (double value : candidate) if (std::abs(value) > std::sqrt(std::numeric_limits<double>::epsilon()) * largest)
        scale = std::min(scale, std::abs(value));
    if (!std::isfinite(scale)) return {};
    for (double& value : candidate) value = std::round(value / scale);
    return conserved(candidate) ? candidate : std::vector<double>{};
}

void restrict_inventory_balances(CompiledSystem& compiled, const std::vector<bool>& active) {
    std::vector<std::size_t> columns;
    for (std::size_t i = 0; i < active.size(); ++i) if (active[i]) columns.push_back(i);
    Eigen::MatrixXd restricted(compiled.B.size(), columns.size());
    for (std::size_t k = 0; k < compiled.B.size(); ++k)
        for (std::size_t j = 0; j < columns.size(); ++j) restricted(k, j) = compiled.B[k][columns[j]];
    const auto rank = static_cast<std::size_t>(numerical_rank(restricted));
    auto basis = compiled.B;
    // The shared SVD owner decides rank; full-column pivot operations only realise its L B.
    for (std::size_t k = 0; k < rank; ++k) {
        std::size_t pivot = k, column = columns.front();
        double largest = 0.0;
        for (std::size_t r = k; r < basis.size(); ++r) for (auto i : columns)
            if (std::abs(basis[r][i]) > largest) { largest = std::abs(basis[r][i]); pivot = r; column = i; }
        if (!(largest > 0.0)) throw std::invalid_argument("rank-deficient inventory face");
        std::swap(basis[pivot], basis[k]);
        const double divisor = basis[k][column];
        for (double& value : basis[k]) value /= divisor;
        for (std::size_t r = 0; r < basis.size(); ++r) if (r != k) {
            const double factor = basis[r][column];
            for (std::size_t i = 0; i < active.size(); ++i) basis[r][i] -= factor * basis[k][i];
            basis[r][column] = 0.0;
        }
        columns.erase(std::find(columns.begin(), columns.end(), column));
    }
    for (std::size_t k = rank; k < basis.size(); ++k) {
        auto restriction = reconstruct_conserved_functional(basis[k], compiled.problem.reactions);
        bool state_zero = !restriction.empty();
        if (state_zero) for (std::size_t i = 0; i < active.size(); ++i)
            state_zero = state_zero && (!active[i] || restriction[i] == 0.0);
        if (restriction.empty() || !exact_zero_dot(restriction, compiled.n_feed)
            || !state_zero) throw std::invalid_argument("infeasible_inventory: discarded state balance");
        compiled.inventory_restrictions.push_back(std::move(restriction));
    }
    basis.resize(rank);
    compiled.B = basis;
    compiled.rank = rank;
    compiled.balance = matvec(compiled.B, compiled.n_feed);
    for (auto& row : basis) {
        std::vector<double> state;
        for (std::size_t i = 0; i < active.size(); ++i) if (active[i]) state.push_back(row[i]);
        row = std::move(state);
    }
    compiled.conserves_total_moles = conserves_total_moles(basis);
}

namespace {
// Equality-constrained amount programs.
InventoryStatus optimize(Highs& lp) {
    if (lp.run() != HighsStatus::kError) {
        switch (lp.getModelStatus()) {
        case HighsModelStatus::kOptimal: return InventoryStatus::Optimal;
        case HighsModelStatus::kInfeasible: return InventoryStatus::Infeasible;
        case HighsModelStatus::kUnbounded: return InventoryStatus::Unbounded;
        default: break;
        }
    }
    return InventoryStatus::NumericalFailure;
}

InventoryStatus amount_program(Highs& lp, const Eigen::MatrixXd& matrix, const std::vector<double>& rhs,
    const std::vector<double>& upper, const std::vector<double>& cost) {
    lp.setOptionValue("output_flag", false);
    lp.setOptionValue("threads", 1);
    lp.setOptionValue("solver", "simplex");
    const double tolerance = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    // Keep the original equality basis. HiGHS drops entries at or below its matrix floor.
    if (lp.setOptionValue("presolve", "off") != HighsStatus::kOk ||
        lp.setOptionValue("small_matrix_value", 1e-12) != HighsStatus::kOk ||
        lp.setOptionValue("primal_feasibility_tolerance", tolerance) != HighsStatus::kOk ||
        lp.setOptionValue("dual_feasibility_tolerance", tolerance) != HighsStatus::kOk)
        return InventoryStatus::NumericalFailure;
    const std::vector<double> lower(cost.size(), 0);
    const auto width = static_cast<HighsInt>(cost.size());
    auto objective = cost;
    double scale = 1;
    for (double r : cost) if (r != 0) scale = std::max(scale, 2 * tolerance / std::abs(r));
    for (auto& value : objective) value *= scale;
    if (lp.addVars(width, lower.data(), upper.data()) != HighsStatus::kOk ||
        lp.changeColsCost(0, width - 1, objective.data()) != HighsStatus::kOk) return InventoryStatus::NumericalFailure;
    for (Eigen::Index k = 0; k < matrix.rows(); ++k) {
        std::vector<HighsInt> indices;
        std::vector<double> row;
        double factor = 1;
        for (HighsInt j = 0; j < width; ++j) if (matrix(k, j) != 0) {
            indices.push_back(j);
            row.push_back(matrix(k, j));
            factor = std::max(factor, 2 * tolerance / std::abs(row.back()));
        }
        // Leave headroom below HiGHS' large-matrix limit even for trace targets.
        const double largest = std::max(std::abs(rhs[k]), matrix.row(k).cwiseAbs().maxCoeff());
        if (largest > 0) factor = std::min(factor, 1e12 / largest);
        for (auto& value : row) value *= factor;
        // A matrix-floor warning still supplies a basis. Reconstruct and
        // check it below against every original, unscaled coefficient.
        if (lp.addRow(factor * rhs[k], factor * rhs[k], static_cast<HighsInt>(indices.size()),
                indices.data(), row.data()) == HighsStatus::kError)
            return InventoryStatus::NumericalFailure;
    }
    return optimize(lp);
}

// Reconstruct the vertex in the original units. A basic row slack removes that
// row from the square system, but never from the final inventory check.
bool amount_vertex(const Highs& lp, const Eigen::MatrixXd& matrix, const std::vector<double>& rhs,
    std::vector<double>& amounts) {
    const auto& basis = lp.getBasis();
    if (!basis.valid) return false;
    const auto& bounds = lp.getLp();
    std::vector<HighsInt> rows, basic;
    for (HighsInt k = 0; k < matrix.rows(); ++k)
        if (basis.row_status[k] != HighsBasisStatus::kBasic) rows.push_back(k);
    amounts.assign(matrix.cols(), 0);
    Eigen::Map<Eigen::VectorXd> x(amounts.data(), matrix.cols());
    for (HighsInt j = 0; j < matrix.cols(); ++j) {
        if (basis.col_status[j] == HighsBasisStatus::kBasic) basic.push_back(j);
        else x[j] = basis.col_status[j] == HighsBasisStatus::kUpper ? bounds.col_upper_[j] : bounds.col_lower_[j];
    }
    if (basic.size() != rows.size()) return false;
    const Eigen::Map<const Eigen::VectorXd> b(rhs.data(), matrix.rows());
    if (!basic.empty()) {
        const Eigen::MatrixXd block = matrix(rows, basic);
        const auto lu = block.fullPivLu();
        if (!lu.isInvertible()) return false;
        const auto remainder = core::compensated_defect(matrix, x, b);
        x(basic) = lu.solve(remainder(rows));
    }
    if (!x.allFinite()) return false;
    for (HighsInt j = 0; j < matrix.cols(); ++j)
        if (x[j] < bounds.col_lower_[j] || x[j] > bounds.col_upper_[j]) return false;
    return core::compensated_defect(matrix, x, b).lpNorm<Eigen::Infinity>() <= policy::ADDITION_MATERIAL_BALANCE.value;
}

// HiGHS may leave a basic equality slack at its feasibility tolerance. Complete
// the structural basis, then pivot in the original balances at working precision.
InventoryStatus polish_assemblage(const HighsBasis& basis, const Eigen::MatrixXd& matrix,
    const std::vector<double>& rhs, const std::vector<double>& cost, std::vector<double>& amounts) {
    using Index = Eigen::Index;
    const Index rank = numerical_rank(matrix);
    const Eigen::Map<const Eigen::VectorXd> b(rhs.data(), matrix.rows()), r(cost.data(), matrix.cols());
    amounts.resize(matrix.cols());
    Eigen::Map<Eigen::VectorXd> x(amounts.data(), matrix.cols());
    std::vector<Index> basic;
    if (basis.valid) for (Index j = 0; j < matrix.cols(); ++j)
        if (basis.col_status[j] == HighsBasisStatus::kBasic) basic.push_back(j);
    // If the solver's proposed basis is infeasible, start with the independent
    // present columns in declaration order (the accepted parent is feasible).
    for (bool parent : {false, true}) {
        if (parent) basic.clear();
        for (Index j = 0; j < matrix.cols() && Index(basic.size()) < rank; ++j) {
            basic.push_back(j);
            if (numerical_rank(matrix(Eigen::all, basic)) != Index(basic.size())) basic.pop_back();
        }
        if (Index(basic.size()) != rank) continue;
        // Bland's rule bounds the work by the number of distinct bases. A
        // repeat indicates a numerical cycle, not an admissible optimum.
        std::set<std::vector<Index>> visited;
        while (true) {
            std::sort(basic.begin(), basic.end());
            if (!visited.insert(basic).second) break;
            const Eigen::MatrixXd block = matrix(Eigen::all, basic);
            const auto lu = block.fullPivLu();
            if (lu.rank() != rank) break;
            x.setZero();
            x(basic) = lu.solve(b);
            if (!x.allFinite()) break;
            // A degenerate basic withdrawal can round just below zero. Bound
            // the correction by both solve roundoff and LP primal feasibility,
            // then recheck all original balance rows with the clamped vertex.
            if (x.minCoeff() < 0) {
                const double dust = (rank + 1) * std::numeric_limits<double>::epsilon() * std::max(1., x.maxCoeff());
                if (x.minCoeff() < -std::min(dust, policy::EQUILIBRIUM_ROW_RESIDUAL.value)) break;
                x = x.cwiseMax(0.);
            }
            if (!(core::compensated_defect(matrix, x, b).lpNorm<Eigen::Infinity>() <= policy::ADDITION_MATERIAL_BALANCE.value))
                break;
            const Eigen::VectorXd dual = lu.transpose().solve(r(basic));
            if (!dual.allFinite()) break;
            Index entering = -1, leaving = -1;
            for (Index j = 0; j < matrix.cols(); ++j) {
                if (std::binary_search(basic.begin(), basic.end(), j)) continue;
                const double reduced = r[j] - matrix.col(j).dot(dual);
                const double roundoff = (matrix.rows() + 1) * std::numeric_limits<double>::epsilon()
                    * (std::abs(r[j]) + matrix.col(j).cwiseAbs().dot(dual.cwiseAbs()));
                if (!std::isfinite(reduced) || !std::isfinite(roundoff)) return InventoryStatus::NumericalFailure;
                if (reduced > roundoff) continue;
                const Eigen::VectorXd direction = lu.solve(matrix.col(j));
                if (!direction.allFinite()) return InventoryStatus::NumericalFailure;
                // On the optimal face maximize amounts in declaration order.
                // The exchange is +1 at j and -direction at the basic columns.
                if (reduced >= -roundoff) {
                    Index first = 0;
                    while (first < rank && basic[first] < j && direction[first] == 0) ++first;
                    if (first < rank && basic[first] < j && direction[first] > 0) continue;
                }
                entering = j;
                double step = kHighsInf;
                for (Index i = 0; i < rank; ++i) if (direction[i] > 0) {
                    const double ratio = x[basic[i]] / direction[i];
                    if (ratio < step) { step = ratio; leaving = i; }
                }
                break;
            }
            if (entering == -1) return InventoryStatus::Optimal;
            if (leaving == -1) return InventoryStatus::Unbounded;
            basic[leaving] = entering;
        }
    }
    return InventoryStatus::NumericalFailure;
}
}  // namespace

const char* inventory_cause(InventoryStatus status) {
    switch (status) {
    case InventoryStatus::DependentPresent: return "dependent present columns";
    case InventoryStatus::Infeasible: return "infeasible inventory";
    case InventoryStatus::Unbounded: return "unbounded amount";
    case InventoryStatus::NumericalFailure: return "inventory program numerical failure";
    case InventoryStatus::Optimal: return "optimal";
    }
    throw std::logic_error("unknown inventory status");
}

Assemblage frozen_assemblage(const std::vector<double>& balance,
    const std::vector<std::vector<double>>& columns, const std::vector<double>& entering_cost) {
    const auto present = columns.size() - entering_cost.size();
    Eigen::MatrixXd matrix(balance.size(), columns.size());
    for (std::size_t j = 0; j < columns.size(); ++j)
        matrix.col(j) = Eigen::Map<const Eigen::VectorXd>(columns[j].data(), balance.size());
    if (numerical_rank(matrix.leftCols(present)) < static_cast<Eigen::Index>(present))
        return {InventoryStatus::DependentPresent, {}};
    std::vector<double> upper(columns.size(), kHighsInf), cost(columns.size());
    std::copy(entering_cost.begin(), entering_cost.end(), cost.begin() + present);
    Highs lp;
    auto rhs = balance;
    double unit = 0;
    for (auto value : rhs) unit = std::max(unit, std::abs(value));
    if (unit == 0) unit = 1;
    for (auto& value : rhs) value /= unit;
    auto status = amount_program(lp, matrix, rhs, upper, cost);
    if (status != InventoryStatus::Optimal) return {status, {}};
    std::vector<double> amounts;
    status = polish_assemblage(lp.getBasis(), matrix, rhs, cost, amounts);
    if (status != InventoryStatus::Optimal) return {status, {}};
    std::vector<HighsInt> positive;
    for (HighsInt j = 0; j < matrix.cols(); ++j) {
        if (amounts[j] > 0) positive.push_back(j);
        amounts[j] *= unit;
    }
    const Eigen::Map<const Eigen::VectorXd> x(amounts.data(), matrix.cols()), b(balance.data(), matrix.rows());
    if (!x.allFinite() || !(core::compensated_defect(matrix, x, b).lpNorm<Eigen::Infinity>() <=
                           policy::ADDITION_MATERIAL_BALANCE.value * std::max(1., unit)))
        return {InventoryStatus::NumericalFailure, {}};
    if (numerical_rank(matrix(Eigen::all, positive)) < static_cast<Eigen::Index>(positive.size()))
        return {InventoryStatus::NumericalFailure, {}};
    return {status, std::move(amounts)};
}

// Minimize on the solid face with all fluid inventories held fixed. Pass
// *every* column as a variable-cost column: the incoming basis may be singular.
// Subtract an inventory plane first so proportional Gibbs costs within the
// projected cost uncertainty have exactly the same reduced cost.
InventoryStatus reduce_solid_face(CompiledSystem& c, std::vector<double>& point,
    const std::vector<std::size_t>& indices, EquilibriumResult& result) {
    if (indices.size() < 2) return InventoryStatus::Optimal;
    Eigen::MatrixXd a(c.rank, indices.size());
    std::vector<std::vector<double>> columns;
    for (std::size_t j = 0; j < indices.size(); ++j) {
        columns.push_back(c.solids[indices[j]].balance);
        a.col(j) = Eigen::Map<const Eigen::VectorXd>(columns.back().data(), c.rank);
    }
    const auto lu = a.fullPivLu();
    if (lu.rank() == a.cols()) return InventoryStatus::Optimal;
    core::retain_rank(result.rank_records, lu, "solid_inventory");
    const auto at = c.prepare(point);
    Eigen::VectorXd g(indices.size()), amounts(indices.size());
    for (std::size_t j = 0; j < indices.size(); ++j) {
        g[j] = c.solid_gibbs(at, indices[j]);
        amounts[j] = point[*c.solids[indices[j]].column];
    }
    const Eigen::VectorXd balance = a * amounts;
    // The provisional support is singular. Project the source and arithmetic
    // errors along the same inventory-neutral exchanges as the Gibbs costs.
    auto face_chart = c;
    for (auto s : indices) face_chart.solids[s].present = true;
    RowSeriesWorkspace geometry(at);
    RowSeriesErrors budget;
    const auto rows = face_chart.row_series(geometry, {point}, std::vector<double>(c.extended_control_width()),
        0, false, false, {}, true, &budget);
    if (!budget.reference_cause.empty() || rows.energy != PropertyActionStatus::Available)
        return InventoryStatus::NumericalFailure;
    Eigen::VectorXd errors(indices.size());
    for (std::size_t j = 0; j < indices.size(); ++j) errors[j] = budget.solid_affinity[indices[j]].radius();
    const Eigen::MatrixXd exchange = Eigen::MatrixXd::Identity(a.cols(), a.cols()) - lu.solve(a);
    const Eigen::VectorXd reduced = exchange.transpose() * g;
    const Eigen::VectorXd radii = exchange.cwiseAbs().transpose() * (errors + RowError::gamma(a.cols()) * g.cwiseAbs());
    if (!radii.allFinite() || !reduced.allFinite()) return InventoryStatus::NumericalFailure;
    std::vector<double> costs(indices.size());
    for (std::size_t j = 0; j < indices.size(); ++j) if (std::abs(reduced[j]) > radii[j]) costs[j] = reduced[j];
    const auto face = frozen_assemblage({balance.data(), balance.data() + balance.size()}, columns, costs);
    if (face.status != InventoryStatus::Optimal) return face.status;
    for (std::size_t j = 0; j < indices.size(); ++j) {
        auto& s = c.solids[indices[j]];
        point[*s.column] = face.amounts[j];
        s.present = face.amounts[j] > 0;
    }
    return InventoryStatus::Optimal;
}

// One withdrawal variable per donor cell, shared by all entrants. A present
// crystal may supply up to its current amount. Variables are feed-relative.
Assemblage solid_donor_transfer(const CompiledSystem& c, const PhasePoint& at,
    const std::vector<std::size_t>& entrants, const std::vector<double>& costs) {
    const auto& z = c.model->parameters().charge_number;
    std::vector<std::pair<std::size_t, std::size_t>> cells;
    for (std::size_t p = 0; p < at.amount.size(); ++p) if (at.amount[p] > 0)
        for (auto i : c.problem.phases[p].support) cells.emplace_back(p, i);
    std::vector<std::size_t> donors;
    for (std::size_t s = 0; s < c.solids.size(); ++s) if (c.solids[s].present) donors.push_back(s);
    // Express each upper bound as withdrawal + remainder = inventory.
    // The first variables are retained phase totals, retained solids, then
    // new solids. Thus the shared assemblage pivot rule resolves ties in
    // physical declaration order before selecting individual donor cells.
    const auto phases = at.amount.size();
    const auto entering = phases + donors.size();
    const auto withdraw = entering + entrants.size();
    const auto keep = withdraw + cells.size();
    const auto leaving = keep + cells.size();
    const auto total = c.rank + phases;
    const auto capacity = total + phases;
    std::vector<double> rhs(capacity + cells.size() + donors.size());
    std::vector<std::vector<double>> columns(leaving + donors.size(), std::vector<double>(rhs.size()));
    std::vector<double> objective(columns.size());
    for (std::size_t p = 0; p < phases; ++p) {
        columns[p][total+p] = 1;
        rhs[total+p] = at.amount[p] / c.feed_total;
    }
    for (std::size_t j = 0; j < cells.size(); ++j) {
        const auto [p, i] = cells[j];
        auto& t = columns[withdraw+j];
        rhs[capacity+j] = at.amount[p] * at.composition[p][i] / c.feed_total;
        t[capacity+j] = columns[keep+j][capacity+j] = 1;
        t[total+p] = 1;
        for (std::size_t k = 0; k < c.rank; ++k) t[k] = c.B[k][i];
        if (!z.empty()) t[c.rank+p] = z[i];
    }
    for (std::size_t j = 0; j < donors.size(); ++j) {
        const auto& s = c.solids[donors[j]];
        const auto row = capacity + cells.size() + j;
        rhs[row] = at.point[*s.column] / c.feed_total;
        columns[phases+j][row] = columns[leaving+j][row] = 1;
        for (std::size_t k = 0; k < c.rank; ++k) columns[leaving+j][k] = s.balance[k];
    }
    for (std::size_t j = 0; j < entrants.size(); ++j) {
        for (std::size_t k = 0; k < c.rank; ++k) columns[entering+j][k] = -c.solids[entrants[j]].balance[k];
        objective[entering+j] = costs[j];
    }
    const auto vertex = frozen_assemblage(rhs, columns, objective);
    if (vertex.status != InventoryStatus::Optimal) return vertex;
    std::vector<double> amounts(c.solids.size());
    for (std::size_t j = 0; j < donors.size(); ++j) amounts[donors[j]] = vertex.amounts[phases+j] * c.feed_total;
    for (std::size_t j = 0; j < entrants.size(); ++j) amounts[entrants[j]] = vertex.amounts[entering+j] * c.feed_total;
    return {vertex.status, std::move(amounts)};
}

DonorTransfer donor_transfer(const CompiledSystem& c, const PhasePoint& at, const std::vector<double>& trial) {
    const auto& z = c.model->parameters().charge_number;
    const auto target = matvec(c.B, trial);
    // A neutral species alone in its only balance supplies a scalar capacity.
    // Its trace fraction never has to survive the LP matrix floor.
    std::vector<bool> independent(trial.size());
    std::vector<std::size_t> coupled;
    for (std::size_t k = 0; k < c.rank; ++k) {
        const auto& row = c.B[k];
        const auto nonzero = [](double v) { return v != 0; };
        const auto first = std::find_if(row.begin(), row.end(), nonzero);
        const auto i = first - row.begin();
        if (first != row.end() && !z[i] && std::none_of(first + 1, row.end(), nonzero)
            && std::count_if(c.B.begin(), c.B.end(), [&](const auto& b) { return b[i] != 0; }) == 1)
            independent[i] = true;
        else coupled.push_back(k);
    }
    std::vector<double> available(trial.size());
    std::vector<std::pair<std::size_t, std::size_t>> cells;
    for (std::size_t p = 0; p < at.amount.size(); ++p) if (at.amount[p] > 0) {
        for (auto i : c.problem.phases[p].support) {
            if (independent[i]) available[i] += at.amount[p] * at.composition[p][i];
            else cells.emplace_back(p, i);
        }
    }
    double capacity = kHighsInf;
    for (std::size_t i = 0; i < trial.size(); ++i) if (independent[i] && trial[i] > 0) {
        if (available[i] == 0) return {InventoryStatus::Optimal, 0, {}};
        capacity = std::min(capacity, available[i] / trial[i]);
    }
    std::vector<double> amounts;
    if (!coupled.empty()) {
        Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(coupled.size() + at.amount.size(), cells.size() + 1);
        std::vector<double> upper(matrix.cols()), cost(matrix.cols());
        for (std::size_t j = 0; j < cells.size(); ++j) {
            const auto [p, i] = cells[j];
            upper[j] = at.amount[p] * at.composition[p][i] / c.feed_total;
            for (std::size_t k = 0; k < coupled.size(); ++k) matrix(k, j) = c.B[coupled[k]][i];
            matrix(coupled.size() + p, j) = z[i];
        }
        for (std::size_t k = 0; k < coupled.size(); ++k) matrix(k, cells.size()) = -target[coupled[k]];
        upper.back() = capacity / c.feed_total;
        cost.back() = -1;
        Highs lp;
        const std::vector<double> rhs(matrix.rows());
        const auto status = amount_program(lp, matrix, rhs, upper, cost);
        if (status != InventoryStatus::Optimal) return {status, 0, {}};
        if (!amount_vertex(lp, matrix, rhs, amounts)) return {InventoryStatus::NumericalFailure, 0, {}};
        capacity = amounts.back() * c.feed_total;
    }
    if (!std::isfinite(capacity)) return {InventoryStatus::Unbounded, 0, {}};
    DonorTransfer result{InventoryStatus::Optimal, capacity, std::vector<std::vector<double>>(at.amount.size())};
    if (!(capacity > 0)) return result;
    std::size_t j = 0;
    for (std::size_t p = 0; p < at.amount.size(); ++p) if (at.amount[p] > 0) {
        for (auto i : c.problem.phases[p].support) {
            if (independent[i] ? trial[i] == 0 : coupled.empty()) continue;
            const double take = independent[i] ? trial[i] * (at.amount[p] * at.composition[p][i] / available[i])
                : amounts[j++] / amounts.back();
            if (take == 0) continue;
            if (result.per_mole[p].empty()) result.per_mole[p].resize(trial.size());
            result.per_mole[p][i] = take;
        }
    }
    return result;
}

std::vector<InventoryBound> inventory_bounds(const CompiledSystem& c,
    const std::vector<std::size_t>& indices, bool fraction, double floor) {
    core::Scope scope("inventory_bounds");
    const std::size_t n = c.n_feed.size(), width = n + fraction;
    std::vector<double> lower(width, 0.0), upper(width, 0.0);
    for (const auto& phase : c.problem.phases)
        for (const auto i : phase.support) upper[i] = kHighsInf;
    const auto count = std::count(upper.begin(), upper.end(), kHighsInf);
    if (!std::isfinite(floor) || floor < 0.0 || count * floor > 1.0 || (!fraction && floor != 0.0))
        throw std::invalid_argument("invalid conserved-inventory fraction floor");
    for (const auto i : indices) if (i >= n) throw std::invalid_argument("inventory species out of range");
    for (std::size_t i = 0; i < n; ++i) if (upper[i] != 0.0 && fraction) lower[i] = floor;
    if (fraction) upper[n] = kHighsInf;
    Highs lp;
    lp.setOptionValue("output_flag", false);
    lp.setOptionValue("threads", 1);
    bool assembled = lp.addVars(static_cast<HighsInt>(width), lower.data(), upper.data()) != HighsStatus::kError;
    // Solve in q=tau_scale*tau: a tiny nonzero inventory must not be dropped by HiGHS.
    double tau_scale = 1.0;
    if (fraction) for (const double value : c.balance)
        if (value != 0.0) tau_scale = std::min(tau_scale, std::abs(value / c.feed_total));
    std::vector<HighsInt> columns(width);
    std::iota(columns.begin(), columns.end(), 0);
    for (std::size_t k = 0; k < c.rank; ++k) {
        auto row = c.B[k];
        const double rhs = c.balance[k] / c.feed_total;
        if (fraction) row.push_back(-rhs / tau_scale);
        assembled = lp.addRow(fraction ? 0.0 : rhs, fraction ? 0.0 : rhs,
            static_cast<HighsInt>(width), columns.data(), row.data()) != HighsStatus::kError && assembled;
    }
    if (fraction) {
        std::vector<double> row(width, 1.0);
        row[n] = 0.0;
        assembled = lp.addRow(1.0, 1.0, static_cast<HighsInt>(width), columns.data(), row.data())
            != HighsStatus::kError && assembled;
    }
    lp.changeObjectiveSense(ObjSense::kMaximize);
    const auto run = [&]() {
        if (!assembled) return std::string("numerical_failure");
        const auto outcome = lp.run();
        const auto status = lp.getModelStatus();
        if (outcome == HighsStatus::kError) return std::string("numerical_failure");
        if (status == HighsModelStatus::kOptimal) return std::string("optimal");
        if (status == HighsModelStatus::kInfeasible) return std::string("infeasible_inventory");
        if (status == HighsModelStatus::kUnbounded) return std::string("unbounded_amount");
        if (status == HighsModelStatus::kTimeLimit || status == HighsModelStatus::kIterationLimit)
            return std::string("exhausted_work");
        return std::string("numerical_failure");
    };
    const auto diagnose = [&](InventoryBound& r, const std::vector<double>& x) {
        r.witness = x;
        if (x.size() != width || !std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v); }))
            return false;
        r.balance_residual = r.normalization_residual = r.lower_bound_residual = 0.0;
        for (std::size_t k = 0; k < c.rank; ++k) {
            const double value = std::inner_product(c.B[k].begin(), c.B[k].end(), x.begin(), 0.0);
            r.balance_residual = std::max(r.balance_residual,
                std::abs(value - c.balance[k] / c.feed_total * (fraction ? x[n] : 1.0)));
        }
        if (fraction) r.normalization_residual = std::abs(std::accumulate(x.begin(), x.begin() + n, 0.0) - 1.0);
        for (std::size_t j = 0; j < width; ++j)
            r.lower_bound_residual = std::max(r.lower_bound_residual,
                std::max(lower[j] - x[j], upper[j] == 0.0 ? std::abs(x[j]) : 0.0));
        return std::max({r.balance_residual, r.normalization_residual, r.lower_bound_residual})
            <= policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    };
    InventoryBound finite;
    std::string feasibility = "optimal", feasibility_cause;
    if (fraction) {
        lp.changeColCost(static_cast<HighsInt>(n), 1.0);
        feasibility = run();
        finite.lp_error = lp.getInfo().max_primal_infeasibility;
        feasibility_cause = lp.modelStatusToString(lp.getModelStatus());
        if (feasibility == "optimal" || feasibility == "unbounded_amount") {
            auto x = lp.getSolution().col_value;
            if (feasibility == "unbounded_amount") {
                bool has_ray = false;
                std::vector<double> ray(width);
                lp.getPrimalRay(has_ray, ray.data());
                if (has_ray && ray[n] > 0.0) for (std::size_t j = 0; j < width; ++j) x[j] += ray[j];
            }
            x[n] /= tau_scale;
            const bool valid = diagnose(finite, x);
            feasibility = !valid ? "numerical_failure" : x[n] > 0.0 ? "optimal"
                : feasibility == "optimal" ? "infeasible_inventory" : "numerical_failure";
        }
        lp.changeColCost(static_cast<HighsInt>(n), 0.0);
    }
    std::vector<InventoryBound> results;
    for (const auto i : indices) {
        InventoryBound r = finite;
        r.species = i;
        r.supported = upper[i] != 0.0;
        r.floor = floor;
        r.finite_witness = feasibility == "optimal" ? finite.witness : std::vector<double>{};
        r.feasibility_termination = feasibility_cause;
        r.finite_residual = std::max({finite.balance_residual, finite.normalization_residual, finite.lower_bound_residual});
        r.status = feasibility;
        r.termination = feasibility_cause;
        if (feasibility == "optimal") {
            lp.changeColCost(static_cast<HighsInt>(i), 1.0);
            r.status = run();
            r.termination = lp.modelStatusToString(lp.getModelStatus());
            r.lp_error = lp.getInfo().max_primal_infeasibility;
            if (r.status == "optimal") {
                auto x = lp.getSolution().col_value;
                if (fraction) x[n] /= tau_scale;
                if (!fraction && !diagnose(r, x)) {
                    r.witness.clear();
                    r.balance_residual = r.normalization_residual = r.lower_bound_residual = NAN;
                    r.status = lp.clearSolver() == HighsStatus::kError ? "numerical_failure" : run();
                    r.termination = lp.modelStatusToString(lp.getModelStatus());
                    r.lp_error = lp.getInfo().max_primal_infeasibility;
                    if (r.status == "optimal") x = lp.getSolution().col_value;
                }
                if (r.status != "optimal" || !diagnose(r, x)) r.status = "numerical_failure";
                else {
                    r.maximum = x[i] * (fraction ? 1.0 : c.feed_total);
                    if (fraction && x[i] > 0.0) r.log_fraction = std::log(x[i]);
                    if (!fraction) r.feed_normalized_amount = x[i];
                    if (!fraction && x[i] == 0.0) {
                        r.conserved_functional.assign(n, 0.0);
                        const auto& dual = lp.getSolution().row_dual;
                        for (std::size_t k = 0; k < c.rank; ++k)
                            for (std::size_t j = 0; j < n; ++j)
                                r.conserved_functional[j] += dual[k] * c.B[k][j];
                    }
                    r.limiting = fraction && x[n] == 0.0;
                    if (!r.limiting) for (std::size_t j = 0; j < n; ++j)
                        r.amounts_mol.push_back(x[j] * c.feed_total / (fraction ? x[n] : 1.0));
                    if (upper[i] == 0.0) r.status = "structural_zero";
                }
            }
            lp.changeColCost(static_cast<HighsInt>(i), 0.0);
        }
        results.push_back(std::move(r));
    }
    return results;
}

std::vector<double> salt_solute_molalities(
    const HelmholtzModel& model, std::size_t solvent, const SaltMolalities& salts) {
    core::Scope scope("salt_solute_molalities");
    const auto& z = model.parameters().charge_number;
    if (solvent >= z.size() || z[solvent] != 0)
        throw std::invalid_argument("salt recipe requires a declared neutral solvent");
    const std::vector<double> charges(z.begin(), z.end());
    std::vector<double> values(z.size(), 0.0);
    for (const auto& [name, salt] : salts) {
        const auto& [formula, molality] = salt;
        if (!std::isfinite(molality) || molality < 0.0)
            throw std::invalid_argument(name + " requires finite nonnegative formula molality");
        if (formula.empty()) throw std::invalid_argument(name + " requires an ion formula");
        std::vector<double> counts(z.size(), 0.0);
        for (const auto& [ion, count] : formula) {
            if (ion >= z.size() || z[ion] == 0 || count <= 0)
                throw std::invalid_argument(name + " requires positive integer counts of declared ions");
            counts[ion] = count;
        }
        if (!exact_zero_dot(counts, charges))
            throw std::invalid_argument(name + " formula unit must be electroneutral");
        for (const auto& [ion, count] : formula) values[ion] += count * molality;
    }
    return values;
}

std::vector<double> resolve_feed(const HelmholtzModel& model, const FeedSpec& feed) {
    const std::size_t components = model.parameters().component_count();
    auto result = admit_feed(feed, components);
    const auto& masses = model.parameters().molar_mass_kg_per_mol;
    if (feed.kind == FeedKind::MassFractions) {
        for (std::size_t i = 0; i < components; ++i) {
            require_positive(masses[i], "molar mass");
            result[i] /= masses[i];
        }
    } else if (feed.kind == FeedKind::Molalities) {
        if (feed.solvent.empty()) throw std::invalid_argument("molality requires solvent");
        require_positive(feed.solvent_mass_kg, "solvent mass");
        std::vector<bool> is_solvent(components, false);
        double solvent_mass = 0.0;
        std::size_t supplied_solvents = 0;
        for (const std::size_t index : feed.solvent) {
            if (index >= components || is_solvent[index]) {
                throw std::invalid_argument("invalid solvent set");
            }
            is_solvent[index] = true;
            const double amount = feed.values[index];
            if (amount > 0.0) {
                require_positive(masses[index], "molar mass");
                solvent_mass += amount * masses[index];
                ++supplied_solvents;
            }
        }
        if (supplied_solvents == 0 && feed.solvent.size() > 1) {
            throw std::invalid_argument("molality feed omits the relative solvent amounts");
        }
        if (supplied_solvents == 0) solvent_mass = feed.solvent_mass_kg;
        if (!(solvent_mass > 0.0)) throw std::invalid_argument("solvent has zero mass");
        const double mass_scale = feed.solvent_mass_kg / solvent_mass;
        for (std::size_t i = 0; i < components; ++i) {
            if (is_solvent[i]) {
                result[i] = supplied_solvents == 0
                    ? feed.solvent_mass_kg / static_cast<double>(feed.solvent.size())
                        / masses[i]
                        : feed.values[i] * mass_scale;
            } else {
                result[i] = feed.values[i] * feed.solvent_mass_kg;
            }
        }
    }
    const double total = std::accumulate(result.begin(), result.end(), 0.0);
    if (!(std::isfinite(total) && total > 0.0)) {
        throw std::invalid_argument("feed has zero total");
    }
    return result;
}

std::vector<double> resolve_feed(const IdealMoleFraction& model, const FeedSpec& feed) {
    if (model.activity_basis == "molarity" && feed.kind != FeedKind::Amounts)
        throw std::invalid_argument("molarity feed requires absolute mol amounts");
    if (feed.kind != FeedKind::Amounts && feed.kind != FeedKind::MoleFractions)
        throw std::invalid_argument("ideal mole-fraction feed requires mol or mole fractions");
    auto result = admit_feed(feed, model.component_ids.size());
    require_positive(sum(result), "feed total");
    return result;
}

std::vector<std::vector<double>> balance_basis(
    std::size_t components, const std::vector<ReactionSpec>& reactions, CompiledSystem* observations
) {
    if (components == 0) throw std::invalid_argument("no components");
    validate_reaction_set(components, reactions);
    if (reactions.empty()) {
        std::vector<std::vector<double>> identity(components, std::vector<double>(components));
        for (std::size_t i = 0; i < components; ++i) identity[i][i] = 1.0;
        return identity;
    }
    const auto matrix = reaction_matrix(components, reactions);
    const auto svd = matrix.jacobiSvd(Eigen::ComputeFullV);
    const auto snapshot = reaction_basis_rank(svd);
    const auto rank = static_cast<Eigen::Index>(snapshot.rank);
    if (observations) core::retain_rank(observations->rank_records, snapshot);
    if (rank != matrix.rows()) {
        core::Convergence refusal; refusal.residual = NAN; refusal.stop = core::Stop::singular;
        if (!snapshot.basis.empty()) refusal.rank = std::make_shared<core::NumericalRank>(snapshot);
        for (std::size_t row = 0; row < reactions.size(); ++row) {
            Eigen::MatrixXd prefix = matrix.topRows(static_cast<Eigen::Index>(row + 1));
            if (numerical_rank(prefix) <= static_cast<Eigen::Index>(row)) {
                const std::string label = reaction_name(reactions[row], row);
                throw core::DeclarationError("dependent reaction " + label, refusal);
            }
        }
        throw core::DeclarationError("dependent reaction set", refusal);
    }
    // Reduce the SVD null space to echelon form: each row is one conserved moiety with a unit
    // pivot, so a trace moiety (Li+ + LiA) is not mixed into rows of major species, whose
    // rounding would swamp its balance and actions (#172). Pivots are the species taking part
    // in the most reactions (shared H+ or carrier; ties by index), leaving each reaction's
    // peripheral species off the pivots; this is structural, not feed dependent. A candidate
    // is a pivot when the remaining species still carry the full reaction rank, tested on the
    // exact stoichiometry: the SVD columns of dependent species differ only by rounding.
    // Coefficients below sqrt(eps) are rounding of the rational stoichiometry and set to zero.
    const Eigen::Index rows = static_cast<Eigen::Index>(components) - rank;
    const Eigen::MatrixXd space = svd.matrixV().rightCols(rows).transpose();
    std::vector<Eigen::Index> order(components), pivots, rest(components);
    std::iota(order.begin(), order.end(), 0);
    std::iota(rest.begin(), rest.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) {
        return (matrix.col(a).array() != 0.0).count() > (matrix.col(b).array() != 0.0).count();
    });
    for (const Eigen::Index species : order) {
        rest.erase(std::find(rest.begin(), rest.end(), species));
        if (numerical_rank(matrix(Eigen::all, rest)) == rank) pivots.push_back(species);
        else rest.push_back(species);
    }
    const Eigen::MatrixXd echelon = space(Eigen::all, pivots).partialPivLu().solve(space);
    std::vector<std::vector<double>> result(
        static_cast<std::size_t>(rows), std::vector<double>(components, 0.0)
    );
    for (Eigen::Index row = 0; row < rows; ++row) {
        for (std::size_t column = 0; column < components; ++column) {
            const double value = echelon(row, static_cast<Eigen::Index>(column));
            result[static_cast<std::size_t>(row)][column] =
                std::abs(value) > std::sqrt(std::numeric_limits<double>::epsilon()) ? value : 0.0;
        }
    }
    return result;
}

std::vector<std::vector<double>> reaction_target_series(
    double temperature, const std::vector<ReactionSpec>& reactions, std::size_t order,
    const ThermochemistryRecord* thermochemistry, const std::string& standard_state_id
) {
    require_positive(temperature, "temperature");
    if (order > 3) throw std::invalid_argument("reaction target order");
    const double R = GAS_CONSTANT_J_PER_MOL_K;
    std::vector<std::vector<double>> result(order + 1, std::vector<double>(reactions.size(), 0.0));
    for (std::size_t row = 0; row < reactions.size(); ++row) {
        const auto& reaction = reactions[row];
        if (reaction.uses_species_thermochemistry()) {
            const auto label = "reaction " + reaction_name(reaction, row) + " at T=" + std::to_string(temperature) + " K: ";
            if (!thermochemistry) throw std::invalid_argument(label + "MissingRecord");
            const auto source = reaction_thermochemistry_density(*thermochemistry, reaction.stoichiometry, temperature);
            if (source.status != ThermochemistryStatus::Available) throw std::invalid_argument(label + source.cause);
            for (std::size_t k = 0; k <= order; ++k) result[k][row] = source.gibbs_derivatives[k];
            continue;
        }
        // l[k] = d^k ln K / dT^k; t = -R T ln K, so t^(k) = -R (k l[k-1] + T l[k]).
        std::array<double, 4> l{};
        if (reaction.affinity_j_per_mol.has_value()) {
            result[0][row] = *reaction.affinity_j_per_mol;
            continue;
        }
        if (reaction.correlation.has_value()) {
            if (reaction.correlation->standard_state_id != standard_state_id) {
                throw std::invalid_argument("reference-basis-mismatch in reaction "
                                            + reaction_name(reaction, row));
            }
            const auto properties = evaluate_reaction_properties(*reaction.correlation, temperature);
            l = {properties.ln_k, properties.derivative, properties.second_derivative,
                 properties.third_derivative};
        } else {
            l[0] = std::log(*reaction.equilibrium_constant);
        }
        for (std::size_t k = 0; k <= order; ++k) {
            result[k][row] = -R * ((k == 0 ? 0.0 : static_cast<double>(k) * l[k - 1])
                                   + temperature * l[k]);
        }
    }
    return result;
}

std::optional<std::size_t> thermal_reference_missing(
    double temperature, const std::vector<ReactionSpec>& reactions, const std::vector<double>& supplied, const ThermochemistryRecord* thermochemistry
) {
    if (supplied.empty() || reactions.empty()) return std::nullopt;
    const auto targets = reaction_target_series(temperature, reactions, 3, thermochemistry);
    for (std::size_t row = 0; row < reactions.size(); ++row) {
        const double scale = std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, std::abs(targets[0][row]));
        double power = 1.0;
        for (std::size_t k = 1; k <= 3; ++k) {
            power *= temperature;
            if (std::abs(targets[k][row]) * power > scale) return row;
        }
    }
    return std::nullopt;
}

// The minimum-norm gauge and the consistency test are the same for the center and its source columns.
static void check_standard_residual(const Eigen::MatrixXd& matrix, const Eigen::VectorXd& value,
    const Eigen::VectorXd& target, const Eigen::BDCSVD<Eigen::MatrixXd>* factor = nullptr) {
    const double criterion = std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, target.norm());
    const double residual = (matrix * value - target).norm();
    if (residual > criterion) {
        core::Convergence r;
        r.residual = residual;
        r.stop = core::Stop::infeasible;
        if (factor) r.rank = std::make_shared<core::NumericalRank>(core::numerical_rank(*factor, "minimum_norm_standard_state"));
        r.criterion = std::make_shared<policy::Tolerance>(policy::Tolerance{"standard state consistency", criterion,
            policy::Category::AlgorithmTolerance, "sqrt(eps) max(1, norm(target)) J/mol"});
        throw core::DeclarationError("inconsistent standard state", r);
    }
}

struct StandardStateFactor final {
    Eigen::MatrixXd matrix;
    Eigen::BDCSVD<Eigen::MatrixXd> svd;
    explicit StandardStateFactor(Eigen::MatrixXd nu)
        : matrix(std::move(nu)), svd(matrix, Eigen::ComputeThinU | Eigen::ComputeThinV) {}

    std::vector<double> solve(const std::vector<double>& target, bool check) const {
        const Eigen::Map<const Eigen::VectorXd> right(target.data(), target.size());
        const Eigen::VectorXd value = svd.solve(right);
        if (check) check_standard_residual(matrix, value, right, &svd);
        return {value.data(), value.data() + value.size()};
    }
};

std::vector<std::vector<double>> standard_state_series(
    double temperature, std::size_t components, const std::vector<ReactionSpec>& reactions,
    const std::vector<double>& supplied, std::size_t order, const ThermochemistryRecord* thermochemistry,
    std::vector<std::vector<double>>* inverse_map, CompiledSystem* observations
) {
    require_positive(temperature, "temperature");
    if (inverse_map) inverse_map->clear();
    validate_reaction_set(components, reactions);
    std::vector<std::vector<double>> result(order + 1, std::vector<double>(components, 0.0));
    if (reactions.empty() && supplied.empty()) return result;
    const auto targets = reaction_target_series(temperature, reactions, order, thermochemistry);
    auto matrix = reaction_matrix(components, reactions);
    if (!supplied.empty()) {
        if (supplied.size() != components) throw std::invalid_argument("standard state size");
        if (!all_numeric(supplied)) throw std::invalid_argument("invalid standard state");
        if (!reactions.empty()) check_standard_residual(matrix, Eigen::Map<const Eigen::VectorXd>(supplied.data(), components),
            Eigen::Map<const Eigen::VectorXd>(targets[0].data(), reactions.size()));
        result[0] = supplied;
        return result;
    }
    StandardStateFactor factor(std::move(matrix));
    if (observations) core::retain_rank(observations->rank_records, factor.svd, "minimum_norm_standard_state");
    if (inverse_map) {
        inverse_map->assign(components, std::vector<double>(reactions.size()));
        for (std::size_t r = 0; r < reactions.size(); ++r) {
            const Eigen::VectorXd image = factor.svd.solve(Eigen::VectorXd::Unit(reactions.size(), r));
            for (std::size_t i = 0; i < components; ++i) (*inverse_map)[i][r] = image(i);
        }
    }
    for (std::size_t k = 0; k <= order; ++k) result[k] = factor.solve(targets[k], k == 0);
    return result;
}

SpeciesSlopeMap::SpeciesSlopeMap(double temperature, std::size_t components, std::vector<ReactionSpec> reactions)
    : components_(components) {
    require_positive(temperature, "temperature");
    for (auto& reaction : reactions) {
        reaction.equilibrium_constant.reset();
        reaction.correlation.reset();
        reaction.reference.reset();
        reaction.affinity_j_per_mol = 0.0;
        labels_.push_back(reaction_name(reaction, labels_.size()));
    }
    validate_reaction_set(components, reactions);
    if (!reactions.empty()) factor_ = std::make_shared<StandardStateFactor>(reaction_matrix(components, reactions));
}

std::vector<double> SpeciesSlopeMap::operator()(const std::vector<double>& values) {
    if (values.size() != labels_.size()) throw std::invalid_argument("reaction slope count");
    for (std::size_t r = 0; r < values.size(); ++r)
        if (!std::isfinite(values[r])) throw std::invalid_argument("invalid affinity in reaction " + labels_[r]);
    return factor_ ? factor_->solve(values, true) : std::vector<double>(components_, 0.0);
}

bool conserves_total_moles(const std::vector<std::vector<double>>& basis) {
    if (basis.empty()) throw std::invalid_argument("empty balance basis");
    const std::size_t components = basis.front().size();
    Eigen::MatrixXd extended(static_cast<Eigen::Index>(basis.size() + 1),
                             static_cast<Eigen::Index>(components));
    for (std::size_t row = 0; row < basis.size(); ++row) {
        extended.row(static_cast<Eigen::Index>(row)) = Eigen::Map<const Eigen::VectorXd>(
            basis[row].data(), static_cast<Eigen::Index>(components)).transpose();
    }
    extended.row(static_cast<Eigen::Index>(basis.size())).setConstant(
        1.0 / std::sqrt(static_cast<double>(components)));
    return numerical_rank(extended) == numerical_rank(extended.topRows(
        static_cast<Eigen::Index>(basis.size())));
}

std::vector<bool> reaction_participants(std::size_t components, const std::vector<ReactionSpec>& reactions) {
    std::vector<bool> result(components, false);
    for (const auto& reaction : reactions) {
        if (reaction.stoichiometry.size() != components) throw std::invalid_argument("stoichiometry size");
        for (std::size_t i = 0; i < components; ++i) result[i] = result[i] || reaction.stoichiometry[i] != 0.0;
    }
    return result;
}

std::vector<std::size_t> resolve_support(const PhaseSpec& phase, const std::vector<std::size_t>& candidates,
    const std::vector<int>& z, const Parameters* parameters) {
    const bool vapor = phase.kind == PhaseKind::Vapor;
    auto result = phase.support;
    if (result.empty() && !phase.support_declared)
        std::copy_if(candidates.begin(), candidates.end(), std::back_inserter(result),
            [&](std::size_t i) { return !vapor || z[i] == 0; });
    if (result.empty()) throw core::DeclarationError("empty support in phase " + phase.name);
    std::sort(result.begin(), result.end());
    if (std::adjacent_find(result.begin(), result.end()) != result.end())
        throw core::DeclarationError("duplicate support index");
    if (result.back() >= z.size()) throw core::DeclarationError("support index out of range");
    for (const std::size_t i : result)
        if (vapor && z[i] != 0 && !(parameters && (parameters->permittivity_form.is(PermittivityForm::DensityTemperature)
            || parameters->permittivity_form.is(PermittivityForm::DensityTemperatureSusceptibilitySuppression))))
            throw core::DeclarationError("vapor phase " + phase.name + " support contains charged component index "
                + std::to_string(i) + " (z=" + std::to_string(z[i])
                + (parameters && parameters->permittivity_form.is(PermittivityForm::DipolarPerturbation)
                    ? "); explicit charged vapor under DipolarPerturbation is not numerically qualified"
                    : parameters && parameters->permittivity_form.is(PermittivityForm::DensityTemperatureIonSuppression)
                    ? "); charged vapor requires a unit vacuum limit of permittivity"
                    : "); charged vapor outside the condensed domain of the selected permittivity"));
    return result;
}

std::vector<double> matvec(
    const std::vector<std::vector<double>>& matrix, const std::vector<double>& vector
) {
    std::vector<double> result(matrix.size(), 0.0);
    for (std::size_t row = 0; row < matrix.size(); ++row) {
        if (matrix[row].size() != vector.size()) throw std::invalid_argument("matrix width");
        result[row] = std::inner_product(matrix[row].begin(), matrix[row].end(), vector.begin(), 0.0);
    }
    return result;
}



std::string reaction_name(const ReactionSpec& reaction, std::size_t index) {
    return reaction.name.empty() ? std::to_string(index) : reaction.name;
}

void validate_reaction_set(
    std::size_t components, const std::vector<ReactionSpec>& reactions
) {
    if (components == 0) throw std::invalid_argument("no components");
    for (std::size_t row = 0; row < reactions.size(); ++row) {
        const auto& reaction = reactions[row];
        const std::string label = reaction_name(reaction, row);
        if (reaction.stoichiometry.size() != components) {
            throw std::invalid_argument("stoichiometry size does not match components");
        }
        if (!all_numeric(reaction.stoichiometry)) {
            throw std::invalid_argument("invalid stoichiometry in reaction " + label);
        }
        const int targets = reaction.equilibrium_constant.has_value()
            + reaction.affinity_j_per_mol.has_value() + reaction.correlation.has_value();
        if (targets > 1 || (targets == 0 && reaction.reference)) {
            throw std::invalid_argument("inconsistent standard state: reaction " + label
                                        + " needs at most one target; a source reference requires a target");
        }
        if (reaction.affinity_j_per_mol.has_value()
            && !std::isfinite(*reaction.affinity_j_per_mol)) {
            throw std::invalid_argument("invalid affinity in reaction " + label);
        }
        if (reaction.equilibrium_constant.has_value()
            && (!std::isfinite(*reaction.equilibrium_constant)
                || *reaction.equilibrium_constant <= 0.0)) {
            throw std::invalid_argument("equilibrium constant is not positive in reaction "
                                        + label);
        }
    }
}

std::size_t reaction_rank(
    std::size_t components, const std::vector<ReactionSpec>& reactions
) {
    validate_reaction_set(components, reactions);
    return static_cast<std::size_t>(numerical_rank(reaction_matrix(components, reactions)));
}

bool all_numeric(const std::vector<double>& values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
}

}  // namespace epcsaft::equilibrium
