#pragma once

#include "equilibrium/problem.hpp"
#include <Eigen/LU>

namespace epcsaft::equilibrium::action_detail {

using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
using Kind = SolvedStateObservableKind;
using Status = SolvedStateActionStatus;
using Series = std::vector<double>;

template <typename Base>
inline auto vector(const std::vector<Base>& values) {
    return Eigen::Map<const Eigen::Matrix<Base, Eigen::Dynamic, 1>>(values.data(), values.size());
}
inline Series coefficients(const Vector& values) { return {values.data(), values.data() + values.size()}; }
template <typename Base>
inline Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic> matrix(const std::vector<Base>& values, std::size_t rows, std::size_t columns) {
    if (values.size() != rows * columns) throw std::invalid_argument("equilibrium Jacobian shape");
    using RowMajor = Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    return Eigen::Map<const RowMajor>(values.data(), rows, columns);
}
inline double norm(const Vector& v) { return v.lpNorm<Eigen::Infinity>(); }
inline double matrix_norm(const Matrix& m) { return m.cwiseAbs().rowwise().sum().maxCoeff(); }
inline bool moves(const Series& values) { return std::any_of(values.begin(), values.end(), [](double v) { return v != 0.0; }); }

template <typename Base>
struct EquilibratedSystem {
    Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic> scaled;
    Eigen::Matrix<Base, Eigen::Dynamic, 1> row, column;
    Eigen::FullPivLU<decltype(scaled)> lu;
    bool factored = false;
    bool scale_overflow = false;

    explicit EquilibratedSystem(const decltype(scaled)& j) {
        if (!j.size() || !j.allFinite()) return;
        const auto power = [&](Base v) -> Base {
            using std::exp2, std::log2, std::round;
            if (v == 0.0) return 1.0;
            const Base exponent = -round(log2(v));
            // Leave a line unscaled when no finite power of two can normalize it.
            if (exponent >= std::numeric_limits<Base>::max_exponent) {
                scale_overflow = true;
                return 1.0;
            }
            return exp2(std::max(exponent, Base(std::numeric_limits<Base>::min_exponent - 1)));
        };
        column = j.cwiseAbs().colwise().maxCoeff().transpose().unaryExpr(power);
        scaled = j * column.asDiagonal();
        row = scaled.cwiseAbs().rowwise().maxCoeff().unaryExpr(power);
        scaled = row.asDiagonal() * scaled;
        if (scaled.allFinite()) {
            lu.compute(scaled);
            factored = true;
        }
    }

    Status status() const {
        if (!factored || scaled.rows() != scaled.cols()) return Status::NonfiniteJacobian;
        return lu.rank() == scaled.cols() ? Status::Available : Status::RankDeficient;
    }
};

struct EquilibratedFactor : EquilibratedSystem<double> {
    using EquilibratedSystem::EquilibratedSystem;
    mutable std::optional<double> condition;

    double conditioning() const {
        if (!condition) condition = matrix_norm(scaled) * matrix_norm(lu.inverse());
        return *condition;
    }

    Vector solve_scaled(const Vector& rhs) const {
        Vector x = lu.solve(rhs);
        x += lu.solve(core::compensated_defect(scaled, x, rhs));
        return x;
    }

    Vector solve(const Vector& rhs) const { return column.cwiseProduct(solve_scaled(row.cwiseProduct(rhs))); }

    Vector adjoint(const Vector& gradient) const {
        const Vector rhs = column.cwiseProduct(gradient);
        Vector x = lu.transpose().solve(rhs);
        const Vector correction = lu.transpose().solve(core::compensated_defect(scaled.transpose(), x, rhs));
        x += correction;
        return row.cwiseProduct(x);
    }

    double error(const Vector& residual, const Vector& x, const Vector& rhs) const {
        return core::backward_error(norm(residual), matrix_norm(scaled), norm(x), norm(rhs));
    }

    Vector radii(const Matrix& gradients, const Vector& residual, const Vector& floor) const {
        Vector radius(gradients.rows());
        for (Eigen::Index i = 0; i < gradients.rows(); ++i) {
            const Vector g = adjoint(gradients.row(i).transpose());
            radius[i] = std::abs(g.dot(residual)) + g.cwiseAbs().dot(floor);
        }
        return radius;
    }
};

struct Direction {
    Series control;
    double magnitude = 0.0;

    Direction(const CompiledSystem& c, const PhasePoint& at, const SolvedStateActionDirection& d)
        : control(c.extended_control_width()) {
        const auto& p = c.problem;
        const auto n = c.component_count(), source = c.control_width();
        const auto target = c.target_control(0);
        Series scale(control.size(), 1.0);
        control[0] = d.temperature_k;
        control[1] = d.pressure_pa;
        scale[0] = std::max(at.temperature, 1.0);
        scale[1] = std::max(at.pressure, 1.0);
        std::copy(d.feed_amounts_mol.begin(), d.feed_amounts_mol.end(), control.begin() + 2);
        std::copy(d.active_parameters.begin(), d.active_parameters.end(), control.begin() + 2 + n);
        for (std::size_t i = 0; i < n; ++i) scale[2 + i] = std::max(std::abs(c.n_feed[i]), 1.0);
        for (std::size_t i = 0; i < p.reactions.size(); ++i) {
            if (!d.reaction_coefficients.empty())
                std::copy(d.reaction_coefficients[i].begin(), d.reaction_coefficients[i].end(), control.begin() + source + 4 * i);
            scale[source + 4 * i + 1] = at.temperature;
            scale[source + 4 * i + 3] = 1.0 / at.temperature;
        }
        std::copy(d.solid_log_k.begin(), d.solid_log_k.end(), control.begin() + source + 4 * p.reactions.size());
        scale[target] = c.feed_total * GAS_CONSTANT_J_PER_MOL_K * at.temperature;
        scale[target + 1] = c.feed_total * GAS_CONSTANT_J_PER_MOL_K;
        if (p.volume_m3) scale[target + 2] = *p.volume_m3;
        if (p.internal_energy_j) scale.back() = scale[target];
        for (std::size_t i = 0; i < equilibrium_targets.size(); ++i) {
            const auto& f = equilibrium_targets[i];
            if (p.*f.extensive) {
                const auto column = c.target_control(i);
                control[column] = d.*(c.molar_targets[i] ? f.molar_direction : f.extensive_direction);
                if (c.molar_targets[i]) scale[column] /= c.feed_total;
            }
        }
        for (std::size_t i = 0; i < scale.size(); ++i) magnitude = std::max(magnitude, std::abs(control[i]) / scale[i]);
    }
};

struct Tangent {
    Series state;
    double residual = 0.0, rhs_norm = 0.0, solution_norm = 0.0;
};

struct Center {
    PhasePoint at;
    RowSeriesWorkspace geometry{at};
    std::optional<EquilibratedFactor> factor;
    Matrix jacobian;
    std::optional<RowSeries> origin;
    std::map<std::string, SolvedStateActionResult> values;
    std::map<Series, Tangent> first;
    SolvedStateActionDiagnostics info;
    Status gate = Status::Available;
    std::optional<std::pair<std::size_t, std::size_t>> shadow;  // phase, stationary distance column
    bool checked = false, plane = false;
    std::optional<bool> thermal_boundary;

    explicit Center(PhasePoint point) : at(std::move(point)) {}

    RowSeries series(const CompiledSystem& c, const std::vector<Series>& state, const Series& control,
                     bool pairs = false, const std::vector<std::size_t>& parameters = {}, RowSeriesErrors* errors = nullptr) {
        auto path = c.row_series(geometry, state, control, state.size() - 1, plane, pairs, parameters, true, errors);
        // X_i = x_i exp(-D). Keep normalized EOS arguments and release sum X = 1
        // by using the absent amount slot for D in each shadow stationarity row.
        if (shadow && path.energy == PropertyActionStatus::Available)
            for (std::size_t i = 0; i < c.rows.size(); ++i)
                if (c.rows[i].kind == RowKind::Chemical && c.rows[i].phase == shadow->first) {
                    if (errors && errors->reference_cause.empty() && state.size() == 2) {
                        errors->rows[i].magnitude += std::abs(state[1][shadow->second]);
                        ++errors->rows[i].operations;
                    }
                    for (std::size_t j = 1; j < state.size(); ++j) path.rows[j][i] -= state[j][shadow->second];
                }
        return path;
    }
};

template <typename Base>
inline auto physical_scale(const CompiledSystem& c, const PhasePointValues<Base>& at) {
    Eigen::Matrix<Base, Eigen::Dynamic, 1> scale = Eigen::Matrix<Base, Eigen::Dynamic, 1>::Ones(at.point.size());
    if (c.problem.pressure.free) scale[c.primal_size - 1] = pressure_scale(at.pressure);
    if (c.problem.temperature.free) scale[c.primal_size - c.free_intensive_count] = std::max(at.temperature, Base(1));
    for (const auto& solid : c.solids) if (solid.column) scale[*solid.column] = c.feed_total;
    for (const auto& shape : at.shape) if (shape.amount) scale[*shape.amount] = c.feed_total;
    return scale;
}

template <typename Jacobian, typename Scale, typename Base>
inline auto row_floor(const Jacobian& j, const Scale& scale, const RowUncertaintyValues<Base>& u) {
    return core::canonical_row_floor(j, scale, vector(u.terms), vector(u.inner));
}

// Use the ordinary action gates and projectors on an admitted one-sided limit.
struct LimitAction {
    SolvedStateActionBatch batch;
    Series tangent;
    Status status;
    std::string cause;
};
void validate_selectors(const CompiledSystem&, std::vector<SolvedStateObservable>&);
void validate_observable_chart(const CompiledSystem&, const std::vector<SolvedStateObservable>&, std::size_t order);
void validate_direction(const CompiledSystem&, const SolvedStateActionDirection&, std::size_t order);
bool intensive_phase_read(Kind);
LimitAction limit_action(const CompiledSystem&, Center&, const SolvedStateActionRequest&);

}  // namespace epcsaft::equilibrium::action_detail
