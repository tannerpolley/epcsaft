#include "equilibrium/gibbs_minimizer.hpp"

#include "contributions/electrolyte.hpp"
#include "core/bitwise_equal.hpp"
#include "core/linear_error.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "core/x87_precision.hpp"
#include "equilibrium/stoichiometry.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace epcsaft::equilibrium {
namespace {

using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
using Kind = SolvedStateObservableKind;
using Status = SolvedStateActionStatus;
using Series = std::vector<double>;

template <typename Base>
auto vector(const std::vector<Base>& values) {
    return Eigen::Map<const Eigen::Matrix<Base, Eigen::Dynamic, 1>>(values.data(), values.size());
}
Series coefficients(const Vector& values) { return {values.data(), values.data() + values.size()}; }
template <typename Base>
Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic> matrix(const std::vector<Base>& values, std::size_t rows, std::size_t columns) {
    if (values.size() != rows * columns) throw std::invalid_argument("equilibrium Jacobian shape");
    using RowMajor = Eigen::Matrix<Base, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    return Eigen::Map<const RowMajor>(values.data(), rows, columns);
}
double norm(const Vector& v) { return v.lpNorm<Eigen::Infinity>(); }
double matrix_norm(const Matrix& m) { return m.cwiseAbs().rowwise().sum().maxCoeff(); }
bool moves(const Series& values) { return std::any_of(values.begin(), values.end(), [](double v) { return v != 0.0; }); }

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

}  // namespace

SensitivityInfo inspect_sensitivity(const CompiledSystem& c, const Series& point, bool estimate_condition) {
    if (point.empty() || !all_numeric(point)) throw std::invalid_argument("invalid sensitivity point");
    const EquilibratedFactor factor(matrix(c.jacobian(point), c.rows.size(), point.size()));
    SensitivityInfo out;
    if (!factor.factored) return out;
    out.rank = factor.lu.rank();
    out.threshold = factor.lu.threshold();
    out.nonsingular = factor.status() == Status::Available;
    if (estimate_condition && out.nonsingular) out.condition_estimate = factor.conditioning();
    return out;
}

Series solve_implicit(const CompiledSystem& c, const PhasePoint& at, const Series& column,
                      std::optional<core::Convergence>* failure, Series jacobian) {
    const auto n = at.point.size();
    if (!n || !all_numeric(at.point) || !all_numeric(column)) throw std::invalid_argument("invalid implicit direction or point");
    if (jacobian.empty()) jacobian = c.jacobian_at(at);
    const auto refuse = [&](const char* cause, core::Stop stop, const EquilibratedFactor* factor = nullptr, double error = NAN) {
        if (failure) {
            auto r = core::refusal(cause);
            r.stop = stop;
            if (factor && factor->factored)
                r.rank = std::make_shared<core::NumericalRank>(core::numerical_rank(factor->lu, "implicit defining rows"));
            if (std::isfinite(error)) r.residual = error, r.backward_error = error;
            core::retain_first(*failure, r);
        }
        return Series{};
    };
    if (c.rows.size() != n || column.size() != n || jacobian.size() != n * n)
        return refuse("implicit Jacobian shape", core::Stop::infeasible);
    const auto j = matrix(jacobian, n, n);
    const EquilibratedFactor factor(j);
    if (factor.status() == Status::RankDeficient) return refuse("implicit Jacobian rank", core::Stop::singular, &factor);
    if (!factor.factored) return refuse("implicit nonfinite Jacobian", core::Stop::nonfinite);
    const Vector rhs = -vector(column);
    const Matrix scaled_rhs = factor.row.cwiseProduct(rhs);
    const Vector response = factor.column.asDiagonal() * factor.lu.solve(scaled_rhs);
    const double error = core::backward_error(norm(j * response - rhs), matrix_norm(j), norm(response), norm(rhs));
    if (!response.allFinite()) return refuse("implicit nonfinite response", core::Stop::nonfinite, &factor);
    if (!(error <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value))
        return refuse("implicit backward error", core::Stop::stalled, &factor, error);
    return coefficients(response);
}

bool check_held_responses(const CompiledSystem& c, const std::function<Matrix()>& jacobian, const Vector& scale,
                          EquilibriumResult& result) {
    const auto& p = c.model->parameters();
    if (uses_solvent_ratio(p) && std::any_of(p.charge_number.begin(), p.charge_number.end(), [](int z) { return z != 0; }))
        for (std::size_t phase = 0; phase < c.shape.size(); ++phase)
            if (std::count_if(result.held_species.begin(), result.held_species.end(), [&](const auto& cell) {
                    return cell.phase == phase && dielectric_solvent_component(cell.species, p);
                }) >= 2)
                return held_refusal(result, core::Stop::infeasible, "hold_dependent",
                                    "phase " + c.problem.phases[phase].name + " uses a ratio of held solvents");
    const EquilibratedFactor factor(jacobian());
    if (factor.scale_overflow)
        return held_refusal(result, core::Stop::nonfinite, "held_response_unavailable", "scaled Jacobian is nonfinite");
    if (factor.status() != Status::Available)
        return held_refusal(result, factor.factored ? core::Stop::singular : core::Stop::nonfinite,
                            "held_response_unavailable", solved_state_status_name(factor.status()));
    auto record = result.held_species.begin();
    for (std::size_t r = 0; r < c.rows.size(); ++r) {
        const auto& row = c.rows[r];
        if (!row.held_column) continue;
        Vector response = factor.solve(Vector::Unit(scale.size(), r)).cwiseQuotient(scale);
        const auto cell = "species " + std::to_string(row.index) + " in phase " + c.problem.phases[row.phase].name;
        if (!response.allFinite())
            return held_refusal(result, core::Stop::nonfinite, "held_response_unavailable", cell);
        response[*row.held_column] = 0.0;
        const double magnitude = norm(response.head(c.primal_size));
        (record++)->response = magnitude;
        const auto stop = core::classify(magnitude, policy::EQUILIBRIUM_POLISH_CORRECTION, {}, {}, false);
        if (stop != core::Stop::converged)
            return held_refusal(result, stop, "hold_dependent", "state depends on the held fraction of " + cell + ": " + core::optional_number(magnitude));
    }
    return true;
}

Series solve_implicit(const CompiledSystem& c, const PhasePoint& at, const RowSeries& path,
                      std::optional<core::Convergence>* failure) {
    if (path.energy == PropertyActionStatus::Available) return solve_implicit(c, at, path.rows[1], failure);
    if (failure) core::retain_first(*failure, core::refusal(solved_state_status_name(solved_state_status(path.energy))));
    return {};
}

Series sensitivity(const CompiledSystem& c, const Series& point, const Series& lever, std::optional<core::Convergence>* failure) {
    if (lever.size() != c.control_width() && lever.size() != c.extended_control_width())
        throw std::invalid_argument("lever must contain T, P, feed, and active parameter weights");
    const auto at = c.prepare(point, false, nullptr, {}, {}, true);
    RowSeries path;
    path.energy = c.feed_support_status(lever);
    if (path.energy == PropertyActionStatus::Available)
        path = c.row_series(at, {point, Series(point.size())}, lever, 1, false, false, {}, true);
    return solve_implicit(c, at, path, failure);
}

namespace {

struct Unavailable : std::runtime_error {
    Status status;
    explicit Unavailable(Status s, std::string message = {}) : std::runtime_error(message), status(s) {}
};

using Polynomial = Taylor<3>;
Polynomial polynomial(const Series& x) {
    Polynomial p;
    std::copy(x.begin(), x.end(), p.c.begin());
    return p;
}

struct PhaseMap {
    Polynomial amount, volume, density, packing, pressure;
    std::vector<Polynomial> x, mu;
    PhaseMap(const PhaseSeries& phase, const Polynomial& t, std::size_t n, bool ideal)
        : amount(polynomial(phase.amount)), packing(polynomial(phase.packing)), x(n), mu(n) {
        Polynomial total, gv;
        for (std::size_t k = 0; k < phase.point.size(); ++k) {
            volume.c[k] = phase.point[k][1];
            gv.c[k] = phase.gradient[k][1];
            for (std::size_t i = 0; i < n; ++i) {
                x[i].c[k] = phase.point[k][2 + i];
                mu[i].c[k] = phase.gradient[k][2 + i];
                total.c[k] += x[i].c[k];
            }
        }
        density = (ideal ? total : Polynomial(1.0)) / volume;
        const auto inverse_total = 1.0 / total;
        for (auto& xi : x) xi *= inverse_total;
        pressure = GAS_CONSTANT_J_PER_MOL_K * t * (density - gv);
    }
};

bool caloric_property(PropertyObservable o) {
    return static_cast<std::size_t>(o) < CALORIC_PROPERTY_COUNT && property_family(o) != 1;
}
bool system_caloric(Kind k) { return k == Kind::SystemEnthalpy || k == Kind::SystemEntropy || k == Kind::SystemInternalEnergy; }
bool caloric_observable(const SolvedStateObservable& o) {
    return system_caloric(o.kind) || o.kind == Kind::PhaseGibbsMolarVolume ||
           (o.kind == Kind::PhaseProperty && caloric_property(*o.property));
}

bool phase_entropy(const SolvedStateObservable& o) {
    return o.kind == Kind::PhaseProperty && caloric_property(*o.property) && property_kind(*o.property) == 2;
}

struct Projection {
    const CompiledSystem& c;
    const PhasePoint& at;
    const RowSeries& path;
    const ReferenceCalorics* ref;
    std::size_t order;
    SolvedStateActionDiagnostics& diagnostics;
    bool regular_entropy = false;
    Polynomial t = polynomial(path.temperature), p = polynomial(path.pressure);
    std::vector<PhaseMap> phase;

    Projection(const CompiledSystem& compiled, const PhasePoint& center, const RowSeries& rows, const ReferenceCalorics* reference,
               std::size_t degree, SolvedStateActionDiagnostics& info)
        : c(compiled), at(center), path(rows), ref(reference), order(degree), diagnostics(info) {
        for (const auto& item : path.phase) phase.emplace_back(item, t, c.component_count(), c.model->parameters().ideal_gas);
    }

    Polynomial gibbs(std::size_t ph, std::size_t a, std::size_t b) const {
        if (!ref) return {};
        if (ref->status != Status::Available) throw Unavailable(ref->status, ref->message);
        if (ref->thermal_boundary && moves(Series(t.c.begin() + 1, t.c.end())))
            throw Unavailable(Status::ThermalBoundary, "record derivative crosses an interval endpoint");
        auto dt = t, dp = p;
        dt.c[0] = dp.c[0] = 0.0;
        const auto n = c.component_count();
        std::vector<Polynomial> parameters(c.model->active_parameters().size());
        for (std::size_t k = 1; k <= order; ++k)
            for (std::size_t j = 0; j < parameters.size(); ++j) parameters[j].c[k] = path.phase[ph].point[k][2 + n + j];
        Polynomial result;
        try {
            result = ref->source(path, a, b, phase[ph].x, dt, dp, parameters);
        } catch (const ReferenceUnavailable& error) {
            throw Unavailable(Status::ReferenceUnavailable, error.what());
        }
        for (const auto& e : ref->gibbs) {
            if (e.temperature_order < a || e.pressure_order < b ||
                e.temperature_order - a + e.pressure_order - b + e.parameter.has_value() + e.second_parameter.has_value() > order)
                continue;
            const auto weight = e.term(Polynomial(1.0), a, b, dt, dp, parameters);
            if (std::all_of(weight.c.begin(), weight.c.begin() + order + 1, [](double v) { return v == 0.0; })) continue;
            for (std::size_t i = 0; i < n; ++i) result += e.column.values[i] * weight * phase[ph].x[i];
        }
        return result;
    }

    Polynomial property(std::size_t ph, PropertyObservable property, SolvedStateActionResult& item);
    Polynomial system(Kind kind, SolvedStateActionResult& item);
    Polynomial get(SolvedStateActionResult& item);
};

Polynomial Projection::property(std::size_t ph, PropertyObservable o, SolvedStateActionResult& item) {
    const auto& model = *c.model;
    const auto& m = phase[ph];
    const auto kind = property_kind(o);
    const bool referenced = ref && caloric_property(o);
    const bool cv = referenced && kind == 4;
    const auto eos = referenced ? property_observable(1, kind) : o;
    if (c.problem.critical && c.problem.phases.front().support.size() == 1 &&
        (o == PropertyObservable::ResidualIsobaricHeatCapacity || o == PropertyObservable::TotalIsobaricHeatCapacity))
        throw Unavailable(Status::PressureSingular);
    const std::vector<PropertyObservable> requested = cv
        ? std::vector{eos, PropertyObservable::MolarVolumeTemperatureDerivative, PropertyObservable::MolarVolumePressureDerivative}
        : std::vector{eos};
    Series x;
    for (const auto& xi : m.x) x.push_back(xi.c[0]);
    const auto& z = model.parameters().charge_number;
    std::array<DensityActionDirection, 4> directions;
    for (std::size_t k = order ? 1 : 0; k <= order; ++k) {
        auto& d = directions[k];
        d.temperature = k ? t.c[k] : 0.0;
        d.molar_density = k ? m.density.c[k] : 0.0;
        double sum = 0.0, charge = 0.0, count = 0.0, z1 = 0.0, zz = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            d.composition.push_back(k ? m.x[i].c[k] : 0.0);
            sum += d.composition[i];
            charge += z[i] * d.composition[i];
            if (x[i] <= 0.0) continue;
            ++count;
            z1 += z[i];
            zz += z[i] * z[i];
        }
        // Correct roundoff on the positive support, retaining the trace coefficients.
        const double det = count * zz - z1 * z1;
        const double a = det ? (sum * zz - charge * z1) / det : sum / count;
        const double b = det ? (count * charge - z1 * sum) / det : 0.0;
        for (std::size_t i = 0; i < x.size(); ++i)
            if (x[i] > 0.0) d.composition[i] -= a + b * z[i];
        for (const auto& active : model.active_parameters())
            d.parameter.push_back({active.family, active.indices, k ? path.phase[ph].point[k][2 + x.size() + d.parameter.size()] : 0.0});
    }
    std::array<Polynomial, 3> value;
    const auto add = [&](std::size_t k, double weight, std::vector<DensityActionDirection> ds) {
        const auto mixing = regular_entropy ? HelmholtzModel::AbsentIdealMixing::RegularPart
                                            : HelmholtzModel::AbsentIdealMixing::Include;
        const auto actions = model.density_actions(t.c[0], m.density.c[0], x, requested, ds, mixing);
        if (k == order) item.property_diagnostics = actions.diagnostics;
        diagnostics.maximum_energy_order = std::max(diagnostics.maximum_energy_order, actions.maximum_energy_order);
        for (std::size_t i = 0; i < requested.size(); ++i) {
            const auto& r = actions.results.at(o == PropertyObservable::LogFugacityCoefficient ? item.observable.component : i);
            if (r.status != PropertyActionStatus::Available) {
                const auto status = solved_state_status(r.status);
                throw Unavailable(status, std::string("phase_property dependency: ") +
                    (r.status == PropertyActionStatus::MissingMolarMass ? "MissingMolarMass" : solved_state_status_name(status)));
            }
            if (k == order) value[i].c[0] = r.value.value_or(NAN);
            if (k) value[i].c[k] += weight * r.action.value_or(NAN);
        }
    };
    for (std::size_t k = order;; --k) {
        add(k, 1.0, {directions[k]});
        if (k == 2) add(2, 0.5, {directions[1], directions[1]});
        if (k == 3) {
            add(3, 1.0, {directions[1], directions[2]});
            add(3, 1.0 / 6.0, {directions[1], directions[1], directions[1]});
        }
        if (k <= 1) break;
    }
    const double R = GAS_CONSTANT_J_PER_MOL_K;
    Polynomial ideal;
    if (regular_entropy) {
        // -R x_i log(x_i) = -R n_i log(n_i)/N + R x_i log(N), with amounts in mol.
        for (const auto& [species, phase] : c.conserved_traces)
            if (phase == ph) ideal += R * m.x[species] * scalar_log(m.amount);
    }
    if (!referenced) return regular_entropy ? value[0] + ideal : value[0];

    if (kind < 2) ideal = gibbs(ph, 0, 0) - t * gibbs(ph, 1, 0);
    else if (kind == 2) {
        ideal += R - gibbs(ph, 1, 0);
        for (const auto& xi : m.x) {
            if (xi.c[0] > 0.0) ideal -= R * xi * scalar_log(xi * m.density);
            else if (regular_entropy) ideal -= R * xi * scalar_log(m.density);
            else if (moves(Series(xi.c.begin() + 1, xi.c.begin() + order + 1)))
                throw Unavailable(Status::SupportChange, "ideal mixing entropy has no finite trace derivative");
        }
    } else ideal = -t * gibbs(ph, 2, 0);

    if (kind == 0) ideal += R * t;
    if (kind == 3) ideal += R;
    if (kind == 1) ideal -= p * gibbs(ph, 0, 1);
    if (cv) {
        const auto vt = value[1] + gibbs(ph, 1, 1), vp = value[2] + gibbs(ph, 0, 2);
        if (!std::isfinite(vp.c[0]) || vp.c[0] == 0.0) throw Unavailable(Status::PressureSingular);
        ideal += t * (vt * vt / vp - value[1] * value[1] / value[2]);
    }
    return property_family(o) == 0 ? ideal : value[0] + ideal;
}

Polynomial Projection::system(Kind kind, SolvedStateActionResult& item) {
    const auto property_kind = kind == Kind::SystemEntropy ? PropertyObservable::TotalEntropy :
        kind == Kind::SystemInternalEnergy ? PropertyObservable::TotalInternalEnergy : PropertyObservable::TotalEnthalpy;
    Polynomial total;
    const auto nonzero = [this](const Polynomial& x) {
        return std::any_of(x.c.begin(), x.c.begin() + order + 1, [](double v) { return v != 0.0; });
    };
    if (kind != Kind::SystemVolume)
        for (std::size_t s = 0; s < c.solids.size(); ++s)
            if (c.solids[s].present && c.problem.solids[s].calorics.empty())
                throw Unavailable(Status::MissingThermochemistry, "solid " + c.problem.solids[s].name + " has no enthalpy record");
    for (std::size_t p = 0; p < phase.size(); ++p)
        if (nonzero(phase[p].amount))
            total += phase[p].amount * (kind == Kind::SystemVolume ? phase[p].volume : property(p, property_kind, item));
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        const auto& solid = c.problem.solids[s];
        const auto amount = polynomial(path.solid_amount[s]);
        const double volume = solid.molar_volume_m3_per_mol;
        if (kind == Kind::SystemVolume) {
            total += amount * volume;
            continue;
        }
        if (!nonzero(amount)) continue;
        if (!ref) throw Unavailable(Status::MissingThermochemistry);
        if (ref->status != Status::Available) throw Unavailable(ref->status, ref->message);
        const auto& data = ref->solid_calorics[s];
        const auto& [value, first, second] = kind == Kind::SystemEntropy ? data.entropy : data.enthalpy;
        auto dt = t;
        dt.c[0] = 0.0;
        Polynomial quantity = value + first * dt + (second / 2.0) * dt * dt;
        if (kind != Kind::SystemEntropy) quantity -= *solid.reference->reference_pressure_pa * volume;
        if (kind == Kind::SystemEnthalpy) quantity += p * volume;
        total += amount * quantity;
    }
    return total;
}

enum class Domain { System, Phase, Solid };
struct Observable {
    const char* name;
    const char* unit;
    Domain domain;
    bool component;
    Polynomial (*get)(Projection&, SolvedStateActionResult&);
};

template <Polynomial PhaseMap::*member>
Polynomial phase_scalar(Projection& p, SolvedStateActionResult& r) {
    return p.phase[r.observable.phase].*member;
}

template <std::vector<Polynomial> PhaseMap::*member>
Polynomial phase_species(Projection& p, SolvedStateActionResult& r) {
    return (p.phase[r.observable.phase].*member)[r.observable.component];
}

template <Polynomial Projection::*member>
Polynomial intensive(Projection& p, SolvedStateActionResult&) { return p.*member; }

template <std::vector<Series> RowSeries::*member, std::size_t SolvedStateObservable::*index>
Polynomial row_projection(Projection& p, SolvedStateActionResult& r) {
    return polynomial((p.path.*member)[r.observable.*index]);
}

Polynomial extensive(Projection& p, SolvedStateActionResult& r) { return p.system(r.observable.kind, r); }

template <PropertyObservable property>
Polynomial frozen_phase(Projection& p, SolvedStateActionResult& r) {
    return p.property(r.observable.phase, property, r);
}

// One map projects both the center and every coefficient of the admitted Taylor path.
const auto& observables() {
    constexpr auto S = Domain::System, P = Domain::Phase, D = Domain::Solid;
    using O = SolvedStateObservable;
    using F = PropertyObservable;
    static const Observable entries[] {
        {"temperature", "K", S, false, intensive<&Projection::t>},
        {"pressure", "Pa", S, false, intensive<&Projection::p>},
        {"standard_minus_plane", "1", S, true, row_projection<&RowSeries::standard_minus_plane, &O::component>},
        {"amount", "mol", P, false, phase_scalar<&PhaseMap::amount>},
        {"amount", "mol", P, true, [](Projection& p, auto& r) {
            return phase_scalar<&PhaseMap::amount>(p, r) * phase_species<&PhaseMap::x>(p, r);
        }},
        {"mole_fraction", "1", P, true, phase_species<&PhaseMap::x>},
        {"volume", "m^3", P, false, [](Projection& p, auto& r) {
            return phase_scalar<&PhaseMap::amount>(p, r) * phase_scalar<&PhaseMap::volume>(p, r);
        }},
        {"molar_density", "mol/m^3", P, false, phase_scalar<&PhaseMap::density>},
        {"packing_fraction", "1", P, false, phase_scalar<&PhaseMap::packing>},
        {"pressure", "Pa", P, false, phase_scalar<&PhaseMap::pressure>},
        {"residual_chemical_potential_over_rt", "1", P, true, phase_species<&PhaseMap::mu>},
        {"property", nullptr, P, false, [](Projection& p, auto& r) { return p.property(r.observable.phase, *r.observable.property, r); }},
        {"log_activity", "1", P, true, [](Projection& p, auto& r) {
            return scalar_log(phase_species<&PhaseMap::x>(p, r) * phase_scalar<&PhaseMap::density>(p, r)) +
                   phase_species<&PhaseMap::mu>(p, r);
        }},
        {"gibbs_molar_volume", "m^3/mol", P, false, [](Projection& p, auto& r) {
            return phase_scalar<&PhaseMap::volume>(p, r) + p.gibbs(r.observable.phase, 0, 1);
        }},
        {"system.enthalpy", "J", S, false, extensive},
        {"system.isobaric_heat_capacity", "J/(mol-feed K)", S, false, nullptr},
        {"amount", "mol", D, false, row_projection<&RowSeries::solid_amount, &O::phase>},
        {"saturation_index", "1", D, false, [](Projection& p, auto& r) {
            return row_projection<&RowSeries::solid_affinity, &O::phase>(p, r) / std::log(10.0);
        }},
        {"loading", "mol/mol", S, false, [](Projection& p, auto&) { return polynomial(p.path.loading); }},
        {"bulk_relative_permittivity", "1", P, false, [](Projection& p, auto& r) {
            const auto ph = r.observable.phase;
            const auto& m = p.phase[ph];
            const auto prefix = [&](const Polynomial& x) { return Series(x.c.begin(), x.c.begin() + p.order + 1); };
            const auto& point = p.path.phase[ph].point;
            std::vector<Series> x;
            for (const auto& xi : m.x) x.push_back(prefix(xi));
            return polynomial(p.c.model->bulk_relative_permittivity_series(prefix(p.t), prefix(m.density), x,
                p.order ? Series(point[1].end() - p.c.model->active_parameters().size(), point[1].end()) : Series{}));
        }},
        {"site_fraction", "1", P, false, [](Projection& p, auto& r) {
            const auto ph = r.observable.phase, s = *r.observable.site;
            const auto& d = p.at.derivative[ph];
            Polynomial x(d.site_fractions[s]);
            if (p.order) x.c[1] = d.site_sensitivity.row(s).dot(vector(p.path.phase[ph].point[1]));
            return x;
        }},
        {"system.entropy", "J/K", S, false, extensive},
        {"system.internal_energy", "J", S, false, extensive},
        {"system.volume", "m^3", S, false, extensive},
        {"compressibility_factor", "1", P, false, frozen_phase<F::CompressibilityFactor>},
        {"isothermal_compressibility", "1/Pa", P, false, frozen_phase<F::IsothermalCompressibility>},
        {"isobaric_expansivity", "1/K", P, false, frozen_phase<F::IsobaricExpansivity>},
        {"speed_of_sound", "m/s", P, false, frozen_phase<F::SpeedOfSound>},
        {"joule_thomson_coefficient", "K/Pa", P, false, frozen_phase<F::JouleThomsonCoefficient>},
        {"log_fugacity_coefficient", "1", P, true, frozen_phase<F::LogFugacityCoefficient>},
        {"phase_fraction", "1", P, false, [](Projection& p, auto& r) {
            Polynomial total;
            for (const auto& phase : p.phase) total += phase.amount;
            return phase_scalar<&PhaseMap::amount>(p, r) / total;
        }}
    };
    static_assert(std::size(entries) == static_cast<std::size_t>(Kind::PhaseFraction) + 1);
    return entries;
}

const Observable& field(Kind k) { const auto i = static_cast<std::size_t>(k);
    if (i >= std::size(observables())) throw std::invalid_argument("solved-state observable kind");
    return observables()[i]; }

Polynomial Projection::get(SolvedStateActionResult& item) {
    if (caloric_observable(item.observable) && ref && ref->status != Status::Available)
        throw Unavailable(ref->status, ref->message);
    return field(item.observable.kind).get(*this, item);
}

bool driven(Kind kind, const EquilibriumProblem& p) {
    return (kind == Kind::Temperature && !p.temperature.free) || (kind == Kind::Pressure && !p.pressure.free);
}

bool eos_motion(const SolvedStateActionDirection& d) { return moves(d.active_parameters); }
void validate_center(const CompiledSystem& c, const EquilibriumResult& result) {
    if (c.problem.prescribed_liquid_composition) throw std::invalid_argument("solved-state actions unavailable for prescribed liquid composition");
    if (c.ideal) throw std::invalid_argument("ideal solved-state actions unavailable");
    if (result.has_state() && !same_result_origin(c, result))
        throw std::invalid_argument("central result does not match the compiled system");
}

SolvedStateObservable resolved(SolvedStateObservable o) {
    o.property = o.resolved_property();
    if (o.phase == SolvedStateObservable::omitted) o.phase = SolvedStateObservable::default_index(o.kind);
    if (o.component == SolvedStateObservable::omitted) o.component = SolvedStateObservable::default_index(o.kind);
    return o;
}

std::vector<SolvedStateObservable> validate(const CompiledSystem& c, const EquilibriumResult& result,
    std::vector<SolvedStateObservable> os, const std::vector<SolvedStateActionDirection>& ds, bool batch = false) {
    validate_center(c, result);
    const auto& p = c.problem;
    const auto order = batch ? 1 : ds.size();
    if (ds.empty() || order > 3) throw std::invalid_argument("solved-state action order");
    if (os.empty()) throw std::invalid_argument("no solved-state observables");
    std::vector<std::string> ids;
    for (auto& o : os) {
        o = resolved(o);
        const auto& f = field(o.kind);
        if (f.domain == Domain::Phase && o.phase >= p.phases.size()) throw std::invalid_argument("solved-state observable phase ordinal");
        if (f.domain == Domain::Solid && o.phase >= p.solids.size()) throw std::invalid_argument("solved-state observable solid ordinal");
        if (f.component && o.component >= c.component_count()) throw std::invalid_argument("solved-state observable component ordinal");
        if (o.kind >= Kind::PhaseCompressibilityFactor &&
            ((!f.component && o.component != SolvedStateObservable::omitted) || o.site || o.plane_uncertainty || o.property))
            throw std::invalid_argument("unexpected solved-state observable selector");
        if (o.kind == Kind::PhaseProperty && static_cast<std::size_t>(*o.property) >= CALORIC_PROPERTY_COUNT)
            throw std::invalid_argument("solved-state property observable");
        if (o.kind == Kind::EquilibriumIsobaricHeatCapacity && (!c.admits_apparent_cp() || order != 1))
            throw std::invalid_argument("apparent Cp requires driven T/P or free T with a fixed-P enthalpy target, and first actions only");
        if (o.kind == Kind::PhaseBulkRelativePermittivity && order != 1)
            throw std::invalid_argument("bulk relative permittivity supports first actions only");
        if (o.kind == Kind::AssociationSiteFraction && order != 1)
            throw std::invalid_argument("observable supports first actions only");
        if (o.kind == Kind::AssociationSiteFraction) validate_phase_site(c.model->parameters(), p.phases[o.phase], o.site);
        if (o.kind == Kind::PhaseLogActivity || o.kind == Kind::PhaseResidualChemicalPotentialOverRt ||
            o.kind == Kind::PhaseLogFugacityCoefficient) {
            const auto& support = p.phases[o.phase].support;
            if (std::find(support.begin(), support.end(), o.component) == support.end())
                throw std::invalid_argument(o.kind == Kind::PhaseLogActivity ? "log activity outside the phase support" :
                    o.kind == Kind::PhaseLogFugacityCoefficient ? "log fugacity coefficient outside the phase support" :
                    "residual chemical potential outside the phase support");
        }
        if (o.kind == Kind::Loading && !p.loading) throw std::invalid_argument("loading action requires a declared affine coordinate");
        const auto id = solved_state_observable_id(o);
        if (std::find(ids.begin(), ids.end(), id) != ids.end()) throw std::invalid_argument("duplicate solved-state observable");
        ids.push_back(id);
    }
    // Failed first-action batches still validate selectors, but have no solved layout to differentiate.
    if (batch && !result.has_state()) return os;
    for (const auto& d : ds) {
        if (p.temperature.free && d.temperature_k != 0.0) throw std::invalid_argument("free temperature is a solved output, not an external control");
        if (p.pressure.free && d.pressure_pa != 0.0) throw std::invalid_argument("free pressure is a solved output, not an external control");
        if (!std::isfinite(d.temperature_k) || !std::isfinite(d.pressure_pa) ||
            d.feed_amounts_mol.size() != c.component_count() || d.active_parameters.size() != c.model->active_parameters().size() ||
            !all_numeric(d.feed_amounts_mol) || !all_numeric(d.active_parameters))
            throw std::invalid_argument("solved-state action direction");
        if ((!d.reaction_coefficients.empty() && d.reaction_coefficients.size() != p.reactions.size()) ||
            (!d.solid_log_k.empty() && d.solid_log_k.size() != p.solids.size()) || !all_numeric(d.solid_log_k))
            throw std::invalid_argument("source direction shape or nonfinite");
        for (const auto& row : d.reaction_coefficients)
            for (double v : row)
                if (!std::isfinite(v) || (v != 0 && !p.standard_gibbs_j_per_mol.empty()))
                    throw std::invalid_argument("reaction direction nonfinite or conflicts with supplied standard Gibbs values");
        for (std::size_t i = 0; i < equilibrium_targets.size(); ++i) {
            const auto& target = equilibrium_targets[i];
            const double extensive = d.*target.extensive_direction, molar = d.*target.molar_direction;
            if (!std::isfinite(extensive) || !std::isfinite(molar) ||
                (extensive != 0 && (c.molar_targets[i] || !(p.*target.extensive))) || (molar != 0 && !c.molar_targets[i]))
                throw std::invalid_argument("target direction must be finite and use the active target's basis");
        }
        const bool moving = eos_motion(d) || d.temperature_k != 0 || d.pressure_pa != 0;
        if (order == 3 && !p.solids.empty() && moving)
            throw std::invalid_argument("solids admit T, P and parameter directions through order two");
    }
    if (result.phase_count != p.phases.size() ||
        !std::equal(result.rows.begin(), result.rows.end(), c.rows.begin(), c.rows.end(), [](const auto& a, const auto& b) {
            return a.kind == b.kind && a.phase == b.phase && a.index == b.index;
        }) || (result.has_state() && result.coordinates.size() != c.unknown_count()))
        throw std::invalid_argument("central result does not match the compiled layout");
    return os;
}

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
    bool checked = false, plane = false;
    std::optional<bool> thermal_boundary;

    explicit Center(PhasePoint point) : at(std::move(point)) {}
};

struct Context {
    const CompiledSystem& c;
    const EquilibriumResult& result;
    Center& center;
    core::Scope& scope;
    std::optional<ReferenceCalorics> ref;
    std::array<std::vector<std::size_t>, 4> parameters;
    std::optional<SolvedStateActionResult> thermal;
    const Tangent* thermal_tangent = nullptr;
    Series reverse;
    double adjoint_residual = 0.0, transpose_condition = 0.0;
    bool use_adjoint = false, cache_first = false;
    SolvedStateActionDiagnostics info;
    const Tangent* last = nullptr;

    Context(const CompiledSystem& system, const EquilibriumResult& central, Center& workspace, core::Scope& span)
        : c(system), result(central), center(workspace), scope(span) {}

    void reference(const std::vector<SolvedStateObservable>&, const std::vector<SolvedStateActionDirection>&, std::size_t);
    SolvedStateActionBatch evaluate(const std::vector<SolvedStateObservable>&, const std::vector<SolvedStateActionDirection>&);
    RowSeries follow(const Series& control, std::size_t order, bool pairs);
    void cp(SolvedStateActionBatch&, const std::vector<SolvedStateObservable>&, const SolvedStateActionDirection&);
    std::optional<double> adjoint(const Direction&, const Tangent*, const Direction&);
    Status admission(const std::vector<Direction>&, std::size_t order);
    bool mixed_entropy_singular(const SolvedStateObservable&, const std::vector<Direction>&,
                                std::array<std::optional<RowSeries>, 2>&);
};

int intensive_group(const Series& control) { return (control[0] != 0.0) + 2 * (control[1] != 0.0); }

void Context::reference(const std::vector<SolvedStateObservable>& os, const std::vector<SolvedStateActionDirection>& ds,
                        std::size_t order) {
    const auto& p = c.problem;
    const bool apparent = std::any_of(os.begin(), os.end(), [](const auto& o) { return o.kind == Kind::EquilibriumIsobaricHeatCapacity; });
    const bool needed = apparent || std::any_of(os.begin(), os.end(), caloric_observable);
    ReferenceJets jets;
    std::size_t extra = 1;
    bool moving = apparent || p.temperature.free || p.pressure.free, pressure = p.pressure.free;
    for (const auto& o : os) {
        const auto kind = o.kind == Kind::PhaseProperty && caloric_property(*o.property) ? property_kind(*o.property) : 0;
        if (kind >= 3) extra = 2;
        pressure |= o.kind == Kind::PhaseGibbsMolarVolume || o.kind == Kind::SystemInternalEnergy || kind == 1 || kind == 4;
    }
    for (const auto& d : ds) {
        moving |= eos_motion(d) || d.temperature_k != 0.0 || d.pressure_pa != 0.0;
        pressure |= d.pressure_pa != 0.0;
    }
    for (std::size_t a = 0; a < c.model->active_parameters().size(); ++a)
        for (const auto& d : ds) {
            if (d.active_parameters[a] == 0.0) continue;
            auto& group = parameters[(d.temperature_k != 0.0) + 2 * (d.pressure_pa != 0.0)];
            if (group.empty() || group.back() != a) group.push_back(a);
        }
    if (!needed || (c.reference_diagnostics.empty() && !c.anchored_calorics() &&
        std::none_of(p.solids.begin(), p.solids.end(), [](const auto& s) { return !s.calorics.empty(); }))) return;
    jets.temperature_order = order == 0 ? extra : moving ? std::min<std::size_t>(4, order + apparent + extra) : 2;
    jets.pressure_order = pressure ? jets.temperature_order : 0;
    for (std::size_t a = 0; a < c.model->active_parameters().size(); ++a)
        if (std::any_of(ds.begin(), ds.end(), [a](const auto& d) { return d.active_parameters[a] != 0.0; })) jets.parameters.push_back(a);
    if (order > 1 && std::count_if(ds.begin(), ds.end(), eos_motion) == 2) jets.pairs = jets.parameters;
    ref = reference_calorics(c, center.at.temperature, center.at.pressure, jets);
}

Status Context::admission(const std::vector<Direction>& directions, std::size_t order) {
    const auto& p = c.problem;
    if (!center.checked) {
        center.checked = true;
        const auto eval = c.evaluate_at(center.at);
        const double residual = maximum_abs(c.classified_residuals(center.at, eval.values));
        center.info.central_residual = residual;
        if (eval.floor > 0.0) center.info.central_floor = eval.floor;
        if (!(residual <= std::min(p.solver_options.value(policy::row), policy::EQUILIBRIUM_ROW_RESIDUAL.value)))
            center.gate = Status::DefiningEquationsNotSatisfied;
        else {
            const auto topology = check_topology(c, result.coordinates).event;
            if (topology == TopologyEvent::PhaseDisappeared) center.gate = Status::PhaseBoundaryNotDifferentiable;
            if (topology == TopologyEvent::PhasesCoalesced) center.gate = Status::NonuniqueCoalescedPhases;
            for (std::size_t s = 0; s < c.solids.size(); ++s)
                if (c.solids[s].column && !c.solids[s].present &&
                    std::abs(c.solid_affinity(center.at, s)) <= p.solver_options.value(policy::row))
                    center.gate = Status::PhaseBoundaryNotDifferentiable;
        }
    }
    info.central_residual = center.info.central_residual;
    info.central_floor = center.info.central_floor;
    if (center.gate != Status::Available) return center.gate;
    const auto& z = c.model->parameters().charge_number;
    const Series charges(z.begin(), z.end());
    Status support = Status::Available;
    for (const auto& d : directions) {
        const Series feed(d.control.begin() + 2, d.control.begin() + 2 + c.n_feed.size());
        if (!exact_zero_dot(charges, feed)) return Status::IonicInsertion;
        const auto status = solved_state_status(c.feed_support_status(d.control));
        if (status == Status::IonicInsertion) return status;
        if (status != Status::Available) support = status;
    }
    if (support != Status::Available) return support;
    if (!center.factor) {
        center.jacobian = matrix(c.jacobian_at(center.at), c.rows.size(), center.at.point.size());
        center.factor.emplace(center.jacobian);
        info.state_factorizations += center.factor->factored;
    }
    const auto& factor = *center.factor;
    if (factor.factored) info.rank = factor.lu.rank();
    if (factor.status() != Status::Available) return factor.status();
    info.condition_estimate = factor.conditioning();
    const bool zero = std::any_of(directions.begin(), directions.end(), [](const auto& d) { return d.magnitude == 0.0; });
    const bool thermal = p.temperature.free || std::any_of(directions.begin(), directions.end(), [](const auto& d) { return d.control[0] != 0.0; });
    const auto& thermo = c.model->thermochemistry();
    if (!zero && thermal && thermal_reference_missing(center.at.temperature, p.reactions, p.standard_gibbs_j_per_mol, thermo ? &*thermo : nullptr))
        return Status::MissingThermochemistry;
    if ((p.critical || p.spinodal) && order > 2) return Status::EnergyOrderUnavailable;
    return Status::Available;
}

RowSeries Context::follow(const Series& control, std::size_t order, bool pairs) {
    const auto& factor = *center.factor;
    std::vector<Series> state{center.at.point};
    std::array<Tangent, 4> coefficients_;
    const auto found = center.first.find(control);
    const auto rows = [&] {
        try {
            const auto k = state.size() - 1;
            auto path = c.row_series(center.geometry, state, control, k, center.plane, pairs,
                                     parameters[intensive_group(control)], true);
            info.maximum_energy_order = std::max(info.maximum_energy_order, path.maximum_energy_order);
            if (path.energy != PropertyActionStatus::Available)
                throw Unavailable(path.energy == PropertyActionStatus::Nonfinite ? Status::NonfiniteJacobian : solved_state_status(path.energy),
                    "residual Helmholtz row contraction");
            return path;
        } catch (const ReferenceUnavailable& e) {
            throw Unavailable(Status::ReferenceUnavailable, e.what());
        }
    };
    for (std::size_t k = 1; k <= order; ++k) {
        if (k == 1 && found != center.first.end()) {
            coefficients_[1] = found->second;
            state.push_back(found->second.state);
            continue;
        }
        state.emplace_back(center.at.point.size());
        const auto partial = rows();
        const Vector rhs = -factor.row.cwiseProduct(vector(partial.rows[k]));
        if (!rhs.allFinite()) throw Unavailable(Status::NonfiniteJacobian, "nonfinite defining row Taylor coefficient");
        const Vector x = factor.solve_scaled(rhs);
        const Vector physical = factor.column.cwiseProduct(x);
        if (!physical.allFinite()) throw Unavailable(Status::NonfiniteJacobian);
        ++info.linear_solves;
        state[k] = coefficients(physical);
        coefficients_[k] = {state[k], 0, norm(rhs), norm(x)};
    }
    auto path = rows();
    const bool thermal_motion = std::any_of(path.temperature.begin() + 1, path.temperature.end(), [](double v) { return v != 0.0; });
    if (thermal_motion) for (const auto& law : c.problem.reactions)
        if (law.correlation && (center.at.temperature == law.correlation->temperature_min ||
                                center.at.temperature == law.correlation->temperature_max))
            throw Unavailable(Status::ThermalBoundary, "reaction law derivative crosses an interval endpoint");
    if (c.has_caloric_condition() && thermal_motion) {
        if (!center.thermal_boundary)
            center.thermal_boundary = center.at.calorics ? center.at.calorics->thermal_boundary :
                reference_calorics(c, center.at.temperature, center.at.pressure, {}).thermal_boundary;
        if (*center.thermal_boundary) throw Unavailable(Status::ThermalBoundary, "caloric condition derivative crosses an interval endpoint");
    }
    for (std::size_t k = 1; k <= order; ++k) {
        auto& a = coefficients_[k];
        a.residual = core::backward_error(norm(factor.row.cwiseProduct(vector(path.rows[k]))),
            matrix_norm(factor.scaled), a.solution_norm, a.rhs_norm);
        info.maximum_linear_residual = std::max(info.maximum_linear_residual.value_or(0.0), a.residual);
        if (!(a.residual <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value)) throw Unavailable(Status::LinearSolveResidual);
    }
    if (cache_first && order == 1)
        last = &center.first.try_emplace(control, std::move(coefficients_[1])).first->second;
    return path;
}

bool Context::mixed_entropy_singular(const SolvedStateObservable& o, const std::vector<Direction>& directions,
                                     std::array<std::optional<RowSeries>, 2>& tangent) {
    // The omitted extensive term is -R n_i log(n_i). Only the trace feed moves n_i.
    // On a molar row the other direction can also differentiate its 1/N prefactor.
    for (const auto& [species, phase] : c.conserved_traces) {
        if (o.kind != Kind::SystemEntropy && o.phase != phase) continue;
        const bool u = directions[0].control[2 + species] != 0.0;
        const bool v = directions[1].control[2 + species] != 0.0;
        if (u && v) return true;
        if (u == v || o.kind == Kind::SystemEntropy) continue;
        const std::size_t other = u ? 1 : 0;
        const auto& d = directions[other];
        const Series feed(d.control.begin() + 2, d.control.begin() + 2 + c.n_feed.size());
        const Series ones(feed.size(), 1.0);
        // Pinned phases hold a fraction of the feed. With no mole-changing reaction or
        // other mobile material phase, the remaining phase holds the balance exactly.
        if (exact_zero_dot(ones, feed)
            && (c.problem.phases[phase].is_pinned()
                || (c.problem.phases.size() - c.pinned_count == 1
                    && std::none_of(c.solids.begin(), c.solids.end(), [](const auto& solid) { return solid.present; })
                    && std::all_of(c.problem.reactions.begin(), c.problem.reactions.end(),
                        [&](const auto& reaction) { return exact_zero_dot(ones, reaction.stoichiometry); }))))
            continue;
        if (!tangent[other]) {
            Series control = d.control;
            for (double& value : control) value /= d.magnitude;
            tangent[other] = follow(control, 1, false);
        }
        if (tangent[other]->phase[phase].amount[1] != 0.0) return true;
    }
    return false;
}

SolvedStateActionBatch empty_batch(const CompiledSystem& c, const std::vector<SolvedStateObservable>& os, std::size_t order) {
    SolvedStateActionBatch out;
    out.diagnostics.equation_count = c.rows.size();
    out.diagnostics.state_dimension = c.unknown_count();
    for (const auto& o : os) {
        SolvedStateActionResult item;
        item.observable = o;
        item.order = order;
        item.unit = field(o.kind).unit ? field(o.kind).unit : property_kind(*o.property) < 2 ? "J/mol" : "J/(mol K)";
        out.results.push_back(std::move(item));
    }
    return out;
}

template <typename Base>
auto physical_scale(const CompiledSystem& c, const PhasePointValues<Base>& at) {
    using Vector = typename PhysicalProjection<Base>::Vector;
    Vector scale = Vector::Ones(at.point.size());
    if (c.problem.pressure.free) scale[c.primal_size - 1] = pressure_scale(at.pressure);
    if (c.problem.temperature.free) scale[c.primal_size - c.free_intensive_count] = std::max(at.temperature, Base(1));
    for (const auto& solid : c.solids) if (solid.column) scale[*solid.column] = c.feed_total;
    for (const auto& shape : at.shape) if (shape.amount) scale[*shape.amount] = c.feed_total;
    return scale;
}

template <typename Jacobian, typename Scale, typename Base>
auto row_floor(const Jacobian& j, const Scale& scale, const RowUncertaintyValues<Base>& u) {
    return core::canonical_row_floor(j, scale, vector(u.terms), vector(u.inner));
}

SolvedStateActionBatch Context::evaluate(const std::vector<SolvedStateObservable>& os, const std::vector<SolvedStateActionDirection>& ds) {
    const auto order = ds.size();
    auto batch = empty_batch(c, os, order);
    scope.probe("results", static_cast<double>(batch.results.size()));
    last = nullptr;
    if (!center.origin)
        center.origin = c.row_series(center.geometry, {center.at.point}, Series(c.extended_control_width()), 0, center.plane);
    Projection origin(c, center.at, *center.origin, ref ? &*ref : nullptr, 0, info);
    const auto species = std::find_if(c.problem.reactions.begin(), c.problem.reactions.end(), [](const auto& r) { return r.uses_species_thermochemistry(); });
    std::vector<bool> deferred(os.size());
    for (std::size_t i = 0; i < os.size(); ++i) {
        auto& item = batch.results[i];
        item.status = Status::Available;
        const auto kind = os[i].kind;
        if (caloric_observable(os[i]) || kind == Kind::EquilibriumIsobaricHeatCapacity) {
            if (c.model->parameters().ideal_gas) {
                item.status = Status::EnergyOrderUnavailable;
                item.diagnostic_message = "ideal-gas solved-state calorics are deferred";
            } else if (species != c.problem.reactions.end()) {
                item.status = Status::ReferenceUnavailable;
                item.diagnostic_message = "species-derived calorics deferred for reaction " + reaction_name(*species, species - c.problem.reactions.begin());
            }
            deferred[i] = item.status != Status::Available;
        }
        if (deferred[i] || kind == Kind::EquilibriumIsobaricHeatCapacity) continue;
        const auto id = solved_state_observable_id(os[i]);
        const auto [it, fresh] = center.values.try_emplace(id, item);
        if (fresh) {
            try {
                const double value = origin.get(item).c[0];
                if (std::isfinite(value)) item.value = value;
                else item.status = Status::Nonfinite;
            } catch (const Unavailable& e) {
                item.status = e.status;
                item.diagnostic_message = e.what();
            }
            it->second = item;
        } else item = it->second;
        item.observable = os[i];
        item.order = order;
    }
    if (!order) return batch;
    std::vector<Direction> controls;
    for (const auto& d : ds) controls.emplace_back(c, center.at, d);
    for (auto& item : batch.results)
        if (driven(item.observable.kind, c.problem))
            item.action = order == 1 ? controls[0].control[item.observable.kind == Kind::Pressure] : 0.0;

    const auto refuse = [&](Status status, std::optional<std::string> message = {}) {
        for (std::size_t i = 0; i < os.size(); ++i) {
            auto& item = batch.results[i];
            if (item.status != Status::Available || driven(item.observable.kind, c.problem)) continue;
            item.status = status;
            item.diagnostic_message = message;
            item.action.reset();
            item.refusal = core::refusal(solved_state_status_name(status));
            if (status == Status::RankDeficient) {
                item.refusal->stop = core::Stop::singular;
                item.refusal->rank = std::make_shared<core::NumericalRank>(core::numerical_rank(center.factor->lu, "RJC"));
            }
            if (status == Status::NonfiniteJacobian) item.refusal->stop = core::Stop::nonfinite;
            if (status == Status::DefiningEquationsNotSatisfied) {
                const auto& policy = c.problem.solver_options;
                const auto* row = policy.criterion(epcsaft::policy::row);
                item.refusal->residual = *info.central_residual;
                item.refusal->criterion = {policy.owners[epcsaft::policy::row],
                    row->value < epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL.value ? row : &epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL};
            }
        }
        return batch;
    };
    if (const auto gate = admission(controls, order); gate != Status::Available) return refuse(gate);
    if (species != c.problem.reactions.end())
        for (const auto& d : ds)
            for (std::size_t r = 0; r < d.reaction_coefficients.size(); ++r)
                if (c.problem.reactions[r].uses_species_thermochemistry() &&
                    std::any_of(d.reaction_coefficients[r].begin(), d.reaction_coefficients[r].end(), [](double v) { return v != 0.0; }))
                    return refuse(Status::ReferenceUnavailable, "species-derived law has no independent coefficients");
    const auto eos_directions = std::count_if(ds.begin(), ds.end(), eos_motion);
    if (!c.reference_diagnostics.empty() && eos_directions > 2)
        return refuse(Status::ReferenceUnavailable, "third EOS-parameter derivative of the reaction reference unavailable");
    if (std::any_of(os.begin(), os.end(), [](const auto& o) { return o.kind == Kind::SpeciesStandardMinusPlane && o.plane_uncertainty; })) {
        const auto n = center.at.point.size();
        const auto u = c.row_uncertainty(center.at);
        if (!u.cause.empty()) return refuse(Status::IllConditioned, u.cause);
        if (result.residuals.size() != n) return refuse(Status::IllConditioned, "defining residual unavailable");
        Matrix g(c.component_count(), n);
        const Series control(c.extended_control_width());
        for (std::size_t j = 0; j < n; ++j) {
            const auto path = c.row_series(center.geometry, {center.at.point, coefficients(Vector::Unit(n, j))}, control, 1, true);
            for (std::size_t i = 0; i < c.component_count(); ++i) g(i, j) = path.standard_minus_plane[i][1];
        }
        const auto& f = *center.factor;
        const Vector floor = row_floor(center.jacobian, physical_scale(c, center.at), u);
        const auto error = core::linear_error(center.jacobian, vector(result.residuals), g, floor, f.row, f.column, &f.lu);
        if (!error.cause.empty()) return refuse(Status::IllConditioned, error.cause);
        for (auto& item : batch.results)
            if (item.observable.kind == Kind::SpeciesStandardMinusPlane && item.observable.plane_uncertainty)
                item.numerical_error = error.radius[item.observable.component];
    }

    double magnitude = 1.0;
    for (const auto& d : controls) magnitude *= d.magnitude;
    const std::size_t paths = std::size_t(1) << (order - 1);
    Series actions(os.size());
    if (magnitude != 0.0 && (use_adjoint || os.size() > 1 || os.front().kind != Kind::EquilibriumIsobaricHeatCapacity)) {
        const bool mixed_trace = order == 2 && std::any_of(c.conserved_traces.begin(), c.conserved_traces.end(),
            [&](const auto& trace) {
                return controls[0].control[2 + trace.first] != 0.0 || controls[1].control[2 + trace.first] != 0.0;
            });
        std::vector<bool> regular_entropy(os.size());
        std::array<std::optional<RowSeries>, 2> tangent;
        if (mixed_trace) for (std::size_t i = 0; i < os.size(); ++i) {
            auto& item = batch.results[i];
            if (item.status != Status::Available || (os[i].kind != Kind::SystemEntropy && !phase_entropy(os[i]))) continue;
            try {
                if (mixed_entropy_singular(os[i], controls, tangent))
                    throw Unavailable(Status::SupportChange, "ideal mixing entropy has no finite trace derivative");
                regular_entropy[i] = true;
            } catch (const Unavailable& e) {
                item.status = e.status;
                item.diagnostic_message = e.what();
            }
        }
        const bool system_pressure = order == 3 && ref && std::any_of(c.problem.reactions.begin(), c.problem.reactions.end(),
            [](const auto& law) { return law.reference && !law.reference->reference_pressure_pa; });
        const bool fifth = order == 3 && ref && std::all_of(ds.begin(), ds.end(), [&](const auto& d) {
            return c.problem.temperature.free || d.temperature_k || eos_motion(d)
                || (system_pressure && (c.problem.pressure.free || d.pressure_pa));
        });
        for (std::size_t mask = 0; mask < paths; ++mask) {
            Series control(c.extended_control_width());
            double weight = 1.0;
            for (std::size_t j = 0; j < order; ++j) {
                const double sign = j && (mask & (std::size_t(1) << (j - 1))) ? -1.0 : 1.0;
                weight *= sign;
                for (std::size_t i = 0; i < control.size(); ++i)
                    control[i] += sign * controls[j].control[i] / controls[j].magnitude;
            }
            try {
                const auto path = follow(control, order, eos_directions > 1);
                Projection projection(c, center.at, path, ref ? &*ref : nullptr, order, info);
                for (std::size_t i = 0; i < os.size(); ++i) {
                    auto& item = batch.results[i];
                    if (item.status != Status::Available || driven(os[i].kind, c.problem) || os[i].kind == Kind::EquilibriumIsobaricHeatCapacity) continue;
                    try {
                        if (os[i].kind == Kind::SpeciesStandardMinusPlane && std::any_of(
                            c.conserved_traces.begin(), c.conserved_traces.end(), [&](const auto& trace) {
                                return trace.first == os[i].component && control[2 + trace.first] != 0.0;
                            }))
                            throw Unavailable(Status::SupportChange, "the trace species' supporting potential contains its ideal log fraction");
                        if (system_caloric(os[i].kind) && std::any_of(ds.begin(), ds.end(), [](const auto& d) { return moves(d.solid_log_k); }))
                            throw Unavailable(Status::ReferenceUnavailable, "solid ln K direction carries no temperature slope; system calorics need d(delta ln K_s)/dT");
                        if (fifth && os[i].kind == Kind::PhaseProperty && caloric_property(*os[i].property)
                            && property_kind(*os[i].property) >= 3)
                            throw Unavailable(Status::EnergyOrderUnavailable, "frozen heat capacity needs a fifth-order Gibbs reference");
                        projection.regular_entropy = regular_entropy[i];
                        actions[i] += weight * projection.get(item).c[order];
                    } catch (const Unavailable& e) {
                        item.status = e.status;
                        item.diagnostic_message = e.what();
                    }
                }
            } catch (const Unavailable& e) {
                return refuse(e.status, e.what());
            }
        }
    }
    for (std::size_t i = 0; i < os.size(); ++i) {
        auto& item = batch.results[i];
        if (item.status != Status::Available || item.action || os[i].kind == Kind::EquilibriumIsobaricHeatCapacity) continue;
        const auto& o = os[i];
        const bool trace_amount = o.kind == Kind::PhaseComponentAmount
            && std::find(c.conserved_traces.begin(), c.conserved_traces.end(), std::pair{o.component, o.phase}) != c.conserved_traces.end();
        const auto value = trace_amount
            ? (order == 1 ? controls[0].control[2 + o.component] : 0.0)
            : actions[i] / static_cast<double>(paths) * magnitude;
        if (item.value && std::isfinite(value)) item.action = value;
        else item.status = Status::Nonfinite;
    }
    return batch;
}

bool gibbs_columns(const ReferenceCalorics& ref, std::optional<std::size_t> parameter, std::size_t first, std::size_t last) {
    return std::count_if(ref.gibbs.begin(), ref.gibbs.end(), [&](const auto& g) {
        return !g.pressure_order && !g.second_parameter && g.parameter == parameter &&
               g.temperature_order >= first && g.temperature_order <= last && g.column.status == Status::Available;
    }) == static_cast<std::ptrdiff_t>(last - first + 1);
}

std::optional<double> Context::adjoint(const Direction& d, const Tangent* ordinary, const Direction& t) {
    const auto n = center.at.point.size(), width = c.control_width(), offset = 2 + c.component_count();
    const auto& factor = *center.factor;
    const char* reason = "unrepresented controls";
    const auto run = [&]() -> std::optional<double> {
        if (c.problem.temperature.free || c.problem.pressure.free || c.has_caloric_condition() || c.problem.critical ||
            c.problem.spinodal || !c.solids.empty() || center.plane || d.control[0] != 0 || d.control[1] != 0 ||
            std::any_of(c.conserved_traces.begin(), c.conserved_traces.end(),
                [&](const auto& trace) { return d.control[2 + trace.first] != 0.0; }) ||
            std::any_of(d.control.begin() + width, d.control.end(), [](double v) { return v != 0.0; })) return {};
        reason = "ordinary tangent unavailable";
        if (!ordinary) return {};
        reason = "calorics unavailable";
        if (!ref || ref->status != Status::Available || !gibbs_columns(*ref, {}, 1, 3)) return {};
        reason = "thermal boundary";
        if (ref->thermal_boundary) return {};
        reason = "thermal tangent unavailable";
        if (!thermal_tangent || !thermal->action) return {};
        for (std::size_t a = offset; a < width; ++a) {
            if (d.control[a] == 0.0) continue;
            reason = center.at.parameter_actions ? "parameter calorics unavailable" : "parameter Hessian unavailable";
            if (!center.at.parameter_actions || !gibbs_columns(*ref, a - offset, 0, 2)) return {};
        }
        if (reverse.empty()) {
            Series tangent = thermal_tangent->state;
            for (std::size_t i = 0; i < width; ++i) tangent.push_back(t.control[i] / t.magnitude);
            Vector rhs, x;
            try {
                reverse = c.enthalpy_adjoint(center.at, *ref, parameters[0], tangent, [&](const Series& grad) {
                    const Vector gradient = -vector(grad).head(n);
                    rhs = factor.column.cwiseProduct(gradient);
                    const Vector lambda = factor.adjoint(gradient);
                    x = lambda.cwiseQuotient(factor.row);
                    return coefficients(lambda);
                });
            } catch (const ReferenceUnavailable&) {
                reason = "standard term unavailable";
                return {};
            }
            reason = "third gradient or tape unavailable";
            if (reverse.empty() || !all_numeric(reverse)) {
                reverse.clear();
                return {};
            }
            Vector defect(n);
            for (std::size_t i = 0; i < n; ++i) defect[i] = factor.column[i] * reverse[2 * i + 1];
            const Matrix transpose = factor.scaled.transpose();
            adjoint_residual = core::backward_error(norm(defect), matrix_norm(transpose), norm(x), norm(rhs));
            if (scope.diagnostics_on()) transpose_condition = matrix_norm(transpose) * matrix_norm(factor.lu.inverse().transpose());
            ++info.linear_solves;
        }
        const auto contract = [&](const Tangent& solved, const Direction& control, std::size_t degree) {
            double value = 0.0;
            for (std::size_t i = 0; i < n; ++i) value += reverse[2 * i + degree] * solved.state[i];
            for (std::size_t i = 0; i < width; ++i)
                value += reverse[2 * (n + i) + degree] * (control.control[i] / control.magnitude);
            return value;
        };
        const double action = contract(*ordinary, d, 0) * (d.magnitude * t.magnitude);
        reason = "nonfinite contraction";
        if (!std::isfinite(action)) return {};
        reason = "admitted";
        if (scope.diagnostics_on()) {
            scope.probe("heat_capacity_adjoint_linear", {thermal_tangent->residual, ordinary->residual, adjoint_residual,
                factor.conditioning(), transpose_condition});
            scope.probe("heat_capacity_adjoint_contractions", {action, contract(*thermal_tangent, t, 1) * t.magnitude,
                contract(*ordinary, d, 1) * d.magnitude});
        }
        info.maximum_energy_order = std::max<std::size_t>(info.maximum_energy_order, 3);
        info.maximum_linear_residual = std::max(info.maximum_linear_residual.value_or(0.0), adjoint_residual);
        return action;
    };
    const auto out = run();
    scope.probe("heat_capacity_adjoint", {}, 0, reason);
    return out;
}

void Context::cp(SolvedStateActionBatch& batch, const std::vector<SolvedStateObservable>& os, const SolvedStateActionDirection& d) {
    const auto it = std::find_if(os.begin(), os.end(), [](const auto& o) { return o.kind == Kind::EquilibriumIsobaricHeatCapacity; });
    if (it == os.end()) return;
    auto& out = batch.results[it - os.begin()];
    // A deferred caloric read has no thermal tangent. A refused direction may still have one.
    if (out.status != Status::Available && !out.refusal) return;
    const bool inverse = c.problem.temperature.free, molar = inverse && c.molar_targets.front().has_value();
    const double feed = c.feed_total, basis = molar ? 1.0 : feed;
    const double delta = inverse ? basis * GAS_CONSTANT_J_PER_MOL_K * center.at.temperature : 1.0;
    const auto kind = inverse ? Kind::Temperature : Kind::SystemEnthalpy;
    SolvedStateActionDirection t;
    t.temperature_k = inverse ? 0.0 : 1.0;
    t.feed_amounts_mol.resize(c.n_feed.size());
    t.active_parameters.resize(c.model->active_parameters().size());
    if (inverse) (molar ? t.enthalpy_j_per_mol : t.enthalpy_j) = delta;
    const auto* ordinary = last;
    if (!thermal) {
        thermal = evaluate({{kind}}, {t}).results.front();
        thermal_tangent = last;
    }
    if (thermal->status == Status::Available && thermal->action) {
        out.value = inverse ? delta / (basis * *thermal->action) : *thermal->action / (feed * delta);
        if (!std::isfinite(*out.value)) {
            out.status = Status::Nonfinite;
            return;
        }
    }
    if (out.status != Status::Available) return;
    auto mixed = *thermal;
    if (out.value) {
        const auto action = use_adjoint && center.factor && center.factor->status() == Status::Available ?
            adjoint(Direction(c, center.at, d), ordinary, Direction(c, center.at, t)) : std::nullopt;
        if (action) mixed.action = action;
        else mixed = evaluate({{kind}}, {t, d}).results.front();
        if (mixed.action) {
            const double dfeed = std::accumulate(d.feed_amounts_mol.begin(), d.feed_amounts_mol.end(), 0.0);
            out.action = (inverse ? -delta * *mixed.action / (basis * *thermal->action * *thermal->action) :
                *mixed.action / (feed * delta)) - (molar ? 0.0 : *out.value * dfeed / feed);
        }
    }
    out.status = mixed.status;
    out.property_diagnostics = mixed.property_diagnostics;
    out.diagnostic_message = mixed.diagnostic_message;
    out.refusal = mixed.refusal;
    if (out.action && !std::isfinite(*out.action)) {
        out.status = Status::Nonfinite;
        out.action.reset();
    }
}

std::vector<SolvedStateActionBatch> run_actions(const CompiledSystem& c, const EquilibriumResult& central,
    const std::vector<SolvedStateObservable>& os, const std::vector<SolvedStateActionDirection>& ds,
    bool batch, core::Scope& scope, std::shared_ptr<Center>& center, bool retain_tangents = false) {
    const auto count = batch ? ds.size() : 1;
    const auto order = batch ? 1 : ds.size();
    auto unavailable = [&] { return std::vector(count, empty_batch(c, os, order)); };
    if (!central.success || !central.has_state() || !all_numeric(central.coordinates)) {
        auto out = unavailable();
        if (c.flash_pair && central.convergence.cause == "flash_pair_rank")
            for (auto& batch : out)
                for (auto& item : batch.results) {
                    item.status = Status::RankDeficient;
                    item.diagnostic_message = central.message;
                    item.refusal = central.convergence;
                }
        return out;
    }
    const auto classified = !c.solids.empty() || !central.held_species.empty() ? std::optional(classify_result(c, central)) : std::nullopt;
    const auto& system = classified ? *classified : c;
    std::vector<bool> sites;
    bool plane = false, plane_uncertainty = false, apparent = false;
    for (const auto& o : os) {
        if (o.kind == Kind::AssociationSiteFraction) sites.resize(c.shape.size()), sites[o.phase] = true;
        plane |= o.kind == Kind::SpeciesStandardMinusPlane;
        plane_uncertainty |= o.kind == Kind::SpeciesStandardMinusPlane && o.plane_uncertainty;
        apparent |= o.kind == Kind::EquilibriumIsobaricHeatCapacity;
    }
    const auto association_refusal = [&](Status status, const std::exception& e, const core::Convergence* failure = nullptr) {
        auto out = unavailable();
        std::map<std::size_t, HelmholtzDerivatives> values;
        for (auto& batch : out)
            for (auto& item : batch.results) {
                item.status = status;
                item.diagnostic_message = e.what();
                if (failure) item.property_diagnostics.emplace().first_numerical_failure = *failure;
                if (item.observable.kind != Kind::AssociationSiteFraction) continue;
                const auto ph = item.observable.phase;
                const auto [it, fresh] = values.try_emplace(ph);
                if (fresh) try { it->second = phase_site_values(*c.model, central, ph); }
                    catch (const core::ConvergenceFailure&) {}
                if (!it->second.site_fractions.empty()) item.value = it->second.site_fractions.at(*item.observable.site);
            }
        return out;
    };
    if (!center) try {
        auto at = !order && central.prepared_endpoint && core::bitwise_equal(central.prepared_endpoint->point, central.coordinates) ?
            *central.prepared_endpoint : !order ? system.prepare_values(central.coordinates, true, nullptr, {}, {}, false, true) :
            system.prepare(central.coordinates, false, nullptr, {}, sites, !plane_uncertainty || std::any_of(ds.begin(), ds.end(), eos_motion));
        center = std::make_shared<Center>(std::move(at));
        center->plane = plane;
    } catch (const AssociationJacobianFailure& e) {
        if (sites.empty()) throw;
        return association_refusal(solved_state_status(e.status), e);
    } catch (const core::ConvergenceFailure& e) {
        if (sites.empty() || !e.record.criterion || std::string_view(e.record.criterion->name) != policy::ASSOCIATION_RESIDUAL.name) throw;
        return association_refusal(Status::AssociationResidual, e, &e.record);
    }
    Context actions(system, central, *center, scope);
    actions.use_adjoint = batch && apparent && os.size() > 1;
    actions.cache_first = retain_tangents || actions.use_adjoint;
    actions.reference(os, ds, order);
    std::vector<SolvedStateActionBatch> out;
    for (std::size_t i = 0; i < count; ++i) {
        actions.info = empty_batch(system, {}, order).diagnostics;
        const auto direction = batch ? std::vector{ds[i]} : ds;
        auto result = actions.evaluate(os, direction);
        if (apparent) actions.cp(result, os, direction.front());
        result.diagnostics = actions.info;
        out.push_back(std::move(result));
    }
    if (classified) center->geometry.recorded.reset();
    return out;
}

}  // namespace

void validate_phase_site(const Parameters& parameters, const PhaseSpec& phase, std::optional<std::size_t> site) {
    if (!site) throw std::invalid_argument("association site selector is required");
    if (*site >= parameters.site_component.size()) throw std::invalid_argument("association site ordinal outside the model");
    if (std::find(phase.support.begin(), phase.support.end(), parameters.site_component[*site]) == phase.support.end())
        throw std::invalid_argument("association site owner outside the phase support");
}

HelmholtzDerivatives phase_site_values(const HelmholtzModel& model, const EquilibriumResult& central, std::size_t phase) {
    const auto count = model.parameters().component_count();
    const auto start = central.mole_fractions.begin() + phase * count;
    return model.evaluate(*central.temperature, 1.0 / central.molar_densities[phase],
                          std::vector<double>(start, start + count), DerivativeOrder::Value);
}

std::string solved_state_observable_id(const SolvedStateObservable& observable) {
    const auto o = resolved(observable);
    const auto& f = field(o.kind);
    std::string id;
    if (f.domain != Domain::System)
        id = std::string(f.domain == Domain::Solid ? "solid[" : "phase[") + std::to_string(o.phase) + "].";
    id += f.name;
    if (f.component) id += "[" + std::to_string(o.component) + "]";
    if (o.kind == Kind::AssociationSiteFraction) id += "[" + (o.site ? std::to_string(*o.site) : "unset") + "]";
    if (o.kind == Kind::PhaseProperty) {
        static const char* const family[] = {"Ideal", "Residual", "Total"};
        static const char* const kind[] = {"Enthalpy", "InternalEnergy", "Entropy", "IsobaricHeatCapacity", "IsochoricHeatCapacity"};
        id += "/";
        id += static_cast<std::size_t>(*o.property) < CALORIC_PROPERTY_COUNT ?
            std::string(family[property_family(*o.property)]) + kind[property_kind(*o.property)] : "unknown";
    }
    return id;
}

SolvedStateActionBatch solved_state_actions(const CompiledSystem& c, const EquilibriumResult& central, const SolvedStateActionRequest& r) {
    core::Scope scope("solved_state_actions");
    const auto os = validate(c, central, r.observables, r.directions);
    std::shared_ptr<Center> center;
    return run_actions(c, central, os, r.directions, false, scope, center).front();
}

struct SolvedStateActionWorkspace {
    std::shared_ptr<const char> model;
    std::shared_ptr<const EquilibriumProblem> declaration;
    std::shared_ptr<Center> center;
};

SolvedStateActionBatch solved_state_actions_prepared(const CompiledSystem& c, const EquilibriumResult& central,
    const SolvedStateActionRequest& r, std::shared_ptr<SolvedStateActionWorkspace>& workspace) {
    const auto& p = c.problem;
    const bool reusable = c.solids.empty() && central.held_species.empty() && c.model && c.model->active_parameters().empty() &&
        !p.temperature.free && !p.pressure.free && !c.has_caloric_condition() && r.directions.size() <= 2 &&
        std::all_of(r.directions.begin(), r.directions.end(), [](const auto& d) {
            return d.temperature_k == 0 && d.pressure_pa == 0 && d.reaction_coefficients.empty();
        }) && std::all_of(r.observables.begin(), r.observables.end(), [](const auto& o) { return o.kind == Kind::PhaseComponentAmount; });
    if (!reusable) return solved_state_actions(c, central, r);
    core::Scope scope("solved_state_actions");
    const auto os = validate(c, central, r.observables, r.directions);
    if (!workspace || workspace->model != central.model_identity || workspace->declaration != central.declaration ||
        (workspace->center && !core::bitwise_equal(workspace->center->at.point, central.coordinates)))
        workspace = std::make_shared<SolvedStateActionWorkspace>(SolvedStateActionWorkspace{central.model_identity, central.declaration, {}});
    return run_actions(c, central, os, r.directions, false, scope, workspace->center, true).front();
}

struct SolvedStateCaloricCenter {
    Kind kind;
    std::shared_ptr<const HelmholtzModel> model;
    std::shared_ptr<const EquilibriumProblem> declaration;
    std::shared_ptr<Center> center;
};

std::vector<SolvedStateActionBatch> solved_state_first_actions(const CompiledSystem& c, const EquilibriumResult& central,
    const std::vector<SolvedStateObservable>& observables, const std::vector<SolvedStateActionDirection>& ds,
    std::shared_ptr<const SolvedStateCaloricCenter>* cache) {
    core::Scope scope("solved_state_first_actions");
    const auto os = validate(c, central, observables, ds, true);
    if (!central.has_state()) {
        if (cache) cache->reset();
        return std::vector(ds.size(), empty_batch(c, os, 1));
    }
    const bool retain = cache && central.declaration && central.model_identity == c.model->identity() && os.size() == 1 &&
        (os.front().kind == Kind::SystemEnthalpy || os.front().kind == Kind::EquilibriumIsobaricHeatCapacity);
    auto center = retain && *cache && (*cache)->model->identity() == central.model_identity &&
        (*cache)->declaration == central.declaration && (*cache)->kind == os.front().kind &&
        core::bitwise_equal((*cache)->center->at.point, central.coordinates) ? (*cache)->center : nullptr;
    auto out = run_actions(c, central, os, ds, true, scope, center);
    if (cache) {
        const auto model = retain && center ? c.model->weak_from_this().lock() : nullptr;
        *cache = model ? std::make_shared<SolvedStateCaloricCenter>(SolvedStateCaloricCenter{os.front().kind, model, central.declaration, center}) : nullptr;
    }
    return out;
}

SolvedStateActionResult EquilibriumResult::system_property(const CompiledSystem& c, Kind kind, bool molar) const {
    core::Scope scope("system_property");
    validate_center(c, *this);
    if (!system_caloric(kind) && kind != Kind::SystemVolume)
        throw std::invalid_argument("system enthalpy, entropy, internal energy or volume required");
    if (molar && has_state() && !solid_amounts.empty())
        for (const auto activity : solid_activities(*this))
            if (activity) throw std::invalid_argument("the Mole basis counts fluid phases");
    std::shared_ptr<Center> center;
    auto out = run_actions(c, *this, {resolved({kind})}, {}, false, scope, center).front().results.front();
    if (molar) {
        out.unit = kind == Kind::SystemEntropy ? "J/(mol K)" : out.unit + "/mol";
        if (out.value) *out.value /= fluid_amount_mol().value();
    }
    return out;
}

namespace {
State phase_snapshot(const CompiledSystem& c, const EquilibriumResult& result, std::size_t phase) {
    const auto n = c.component_count();
    const auto first = result.mole_fractions.begin() + phase * n;
    return c.model->state(*result.temperature, result.molar_densities[phase], {first, first + n});
}

double phase_caloric_value(const CompiledSystem& c, const State& state, double pressure,
    CaloricQuantity quantity, CaloricBasis basis, bool mass) {
    if (c.reference_diagnostics.empty() && !c.anchored_calorics()
        && (basis == CaloricBasis::Declared || std::all_of(c.problem.reactions.begin(), c.problem.reactions.end(),
            [](const auto& reaction) { return reaction.uses_species_thermochemistry(); })))
        return state.caloric_on_basis(quantity, basis, mass);
    std::vector<std::size_t> support;
    for (std::size_t i = 0; i < state.composition.size(); ++i)
        if (state.composition[i] > 0.0) support.push_back(i);
    const auto ref = reference_calorics(c, state.temperature, pressure, {}, basis, quantity, support);
    if (ref.status != Status::Available) throw ReferenceUnavailable(ref.message);
    for (const auto& col : ref.gibbs)
        if (col.column.status != Status::Available) throw ReferenceUnavailable(col.column.message);
    const auto ideal = anchored_ideal(ref, support, state.composition, state.molar_volume(), state.temperature, 0.0);
    const auto enthalpy = [&] { return ideal.enthalpy + state.caloric(PropertyObservable::ResidualEnthalpy).value(); };
    const auto entropy = [&] { return ideal.entropy + state.caloric(PropertyObservable::ResidualEntropy).value(); };
    double value = quantity == CaloricQuantity::Entropy ? entropy() : enthalpy();
    if (quantity == CaloricQuantity::Gibbs) value -= state.temperature * entropy();
    const auto converted = mass ? state.mass_specific(value) : std::optional(value);
    if (!converted || !std::isfinite(*converted)) throw std::invalid_argument("nonfinite or missing phase caloric or molar mass");
    return *converted;
}
}  // namespace

double EquilibriumResult::phase_caloric(const CompiledSystem& c, std::size_t phase, CaloricQuantity quantity,
    CaloricBasis basis, bool mass) const {
    core::Scope scope("phase_caloric");
    if (!same_result_origin(c, *this)) throw std::invalid_argument("caloric result does not match the compiled system");
    if (!c.model || !has_state() || phase >= phase_count)
        throw std::invalid_argument("caloric read requires a qualified fluid phase");
    return phase_caloric_value(c, phase_snapshot(c, *this, phase), *pressure, quantity, basis, mass);
}

CoexistenceEnthalpyGap EquilibriumResult::coexistence_enthalpy_gap(const CompiledSystem& c,
    std::size_t liquid, std::size_t vapor, bool mass) const {
    core::Scope scope("coexistence_enthalpy_gap");
    if (!same_result_origin(c, *this)) throw std::invalid_argument("coexistence result does not match the compiled system");
    if (topology_event == TopologyEvent::PhasesCoalesced)
        throw std::invalid_argument("coalesced phases have no coexistence enthalpy gap");
    if (liquid == vapor || !declaration || liquid >= declaration->phases.size() || vapor >= declaration->phases.size()
        || declaration->phases[liquid].kind != PhaseKind::Liquid || declaration->phases[vapor].kind != PhaseKind::Vapor)
        throw std::invalid_argument("unpaired phases: select a liquid and a vapor from the same coexistence result");
    if (!c.model || !has_state() || candidate != Candidate::Published || !requested_tolerance_met.value_or(false)
        || topology_event != TopologyEvent::None)
        throw std::invalid_argument("unqualified coexistence: " + message);
    const auto l = phase_snapshot(c, *this, liquid), v = phase_snapshot(c, *this, vapor);
    if (!(l.pressure_density_derivative > 0.0) || !(v.pressure_density_derivative > 0.0))
        throw std::invalid_argument("unqualified coexistence: nonpositive mechanical slope");
    const bool equal = std::equal(l.composition.begin(), l.composition.end(), v.composition.begin(),
        [](double x, double y) { return std::abs(x - y) <= policy::COMPOSITION_SUM_TOLERANCE.value; });
    const bool pure = l.composition == v.composition && std::count(l.composition.begin(), l.composition.end(), 1.0) == 1;
    // EqID: coexistence_enthalpy_gap
    double gap;
    if (equal || declaration->azeotrope) {
        const double h_l = l.caloric(PropertyObservable::ResidualEnthalpy).value();
        const double h_v = v.caloric(PropertyObservable::ResidualEnthalpy).value();
        if (mass) {
            if (!l.molar_mass || !v.molar_mass) throw std::invalid_argument("coexistence mass enthalpy requires both phase molar masses");
            gap = h_v / *v.molar_mass - h_l / *l.molar_mass;
        } else gap = h_v - h_l;
    } else {
        gap = phase_caloric_value(c, v, *pressure, CaloricQuantity::Enthalpy, CaloricBasis::Declared, mass)
            - phase_caloric_value(c, l, *pressure, CaloricQuantity::Enthalpy, CaloricBasis::Declared, mass);
    }
    if (!std::isfinite(gap)) throw std::invalid_argument("nonfinite coexistence enthalpy gap");
    return {gap, *temperature, *pressure, l.composition, v.composition,
        pure ? "enthalpy of vaporization" : "phase enthalpy difference", mass ? "J/kg" : "J/mol"};
}

template <typename Base>
PhysicalProjection<Base> physical_projection(const CompiledSystem& c, const PhasePointValues<Base>& at) {
    const auto n = c.component_count(), size = 2 + at.amount.size() * (3 + n) + c.problem.loading.has_value();
    PhysicalProjection<Base> out;
    out.values = decltype(out.values)::Zero(size);
    out.scale = decltype(out.scale)::Ones(at.point.size());
    out.gradient = decltype(out.gradient)::Zero(size, at.point.size());
    out.values[0] = at.temperature;
    out.values[1] = at.pressure;
    const auto set = [&](std::size_t i, std::size_t j, Base scale) { out.gradient(i, j) = 1; out.scale[j] = scale; };
    if (c.problem.pressure.free) set(1, c.primal_size - 1, pressure_scale(at.pressure));
    if (c.problem.temperature.free) set(0, c.primal_size - c.free_intensive_count, std::max(wide_math::abs(at.temperature), Base(1)));
    if (c.problem.loading) {
        out.values[size - 1] = at.point[c.loading_column()];
        out.gradient(size - 1, c.loading_column()) = 1;
    }
    for (const auto& s : c.solids) if (s.column) out.scale[*s.column] = c.feed_total;
    for (std::size_t ph = 0; ph < at.amount.size(); ++ph) {
        const auto o = 2 + ph * (3 + n);
        const auto& x = at.composition[ph];
        const auto& support = c.problem.phases[ph].support;
        const Base sum = std::accumulate(x.begin(), x.end(), Base(0));
        out.values[o + 2] = at.amount[ph];
        for (std::size_t i = 0; i < n; ++i) out.values[o + 3 + i] = x[i] / sum;
        if (c.ideal) {
            for (std::size_t j = 0; j < support.size(); ++j) {
                const auto s = support[j];
                out.gradient(o + 2, j) = at.amount[ph] * x[s];
                for (std::size_t i = 0; i < n; ++i) out.gradient(o + 3 + i, j) = x[i] * (Base(i == s) - x[s]);
            }
            continue;
        }
        const auto& shape = at.shape[ph];
        const bool ideal = c.model->parameters().ideal_gas;
        out.values[o] = (ideal ? sum : Base(1)) / at.volume[ph];
        out.values[o + 1] = at.eta[ph];
        if (shape.amount) set(o + 2, *shape.amount, c.feed_total);
        out.gradient(o, shape.volume) = 1;
        out.gradient(o + 1, shape.volume) = ideal ? at.eta[ph] : Base(1);
        if (c.problem.temperature.free)
            out.gradient(o, c.primal_size - c.free_intensive_count) = -at.packing[ph].temperature_derivative / (at.eta[ph] * at.volume[ph]);
        for (std::size_t j = 0; j < support.size(); ++j) {
            const auto s = support[j], col = shape.x[j];
            out.gradient(o, col) = (ideal ? x[s] / sum : Base(0)) - at.packing[ph].component[s] / (at.eta[ph] * at.volume[ph]);
            for (std::size_t i = 0; i < n; ++i)
                out.gradient(o + 3 + i, col) = x[i] / sum * (Base(i == s) - x[s] / sum);
        }
    }
    return out;
}
template PhysicalProjection<double> physical_projection(const CompiledSystem&, const PhasePoint&);
template PhysicalProjection<WiderScalar> physical_projection(const CompiledSystem&, const PhasePointValues<WiderScalar>&);

template <typename Base>
static EquilibriumNumericalEstimates numerical_estimates(const CompiledSystem& declared, const EquilibriumResult& result,
    const PhasePointValues<Base>* prepared, bool plane_rows, const Series& prescribed, bool replay,
    const std::vector<Base>& internal, const DriverLimits* limits) {
    using Vector = typename PhysicalProjection<Base>::Vector;
    if (result.has_state() && !same_result_origin(declared, result))
        throw std::invalid_argument("numerical estimate result does not match the compiled system");
    EquilibriumNumericalEstimates out;
    out.dimension = result.coordinates.size();
    out.precision_bits = std::numeric_limits<Base>::digits;
    if (!result.has_state() || !result.declaration) {
        out.cause = "original_state_unavailable";
        return out;
    }
    try {
        if constexpr (std::is_same_v<Base, double>) {
            const auto* endpoint = result.prepared_endpoint.get();
            if (!endpoint || !core::bitwise_equal(endpoint->point, result.coordinates)) endpoint = nullptr;
            if (prepared != endpoint) prepared = nullptr;
            const auto& stored = result.numerical_estimates;
            if (!replay && !plane_rows && prescribed.empty() && endpoint && stored
                && stored->precision_bits == std::numeric_limits<WiderScalar>::digits
                && stored->dimension == out.dimension && stored->residuals.size() == out.dimension)
                return *stored;
        } else {
            if (!internal.empty() && internal.size() != out.dimension) throw std::invalid_argument("internal coordinate shape");
            if (!vector(internal).allFinite()) {
                out.cause = "nonfinite_internal_coordinates";
                return out;
            }
        }
        const auto c = classify_result(declared, result);
        const auto prepare = [&](const std::vector<Base>& point, bool state_only) {
            if (limits && (limits->expired() || !limits->spend(limits->evaluations, limits->evaluation_cap)))
                throw BudgetExhausted("work budget exhausted during returned-point estimate");
            return c.prepare_values(point, state_only);
        };
        const auto exported = [&] {
            if constexpr (std::is_same_v<Base, double>) return prepare(result.coordinates, false);
            else return prepare(std::vector<Base>(result.coordinates.begin(), result.coordinates.end()), false);
        };
        const auto owned = prepared ? std::nullopt : std::optional(exported());
        const auto& at = owned ? *owned : *prepared;
        if (!(at.pressure > 0.0 && wide_math::isfinite(at.pressure))) {
            out.cause = "nonpositive_or_nonfinite_pressure";
            return out;
        }
        const auto n = at.point.size(), m = c.component_count();
        const auto u = [&] {
            if constexpr (std::is_same_v<Base, double>) return c.row_uncertainty(at);
            else return c.row_uncertainty_at(at, {});
        }();
        if (!u.cause.empty() || c.rows.size() != n) {
            out.cause = u.cause.empty() ? "defining_jacobian_shape" : u.cause;
            return out;
        }
        const auto j = matrix(c.jacobian_at(at), n, n);
        const auto map = plane_rows ? PhysicalProjection<Base>{} : physical_projection(c, at);
        const Vector scale = plane_rows ? physical_scale(c, at) : map.scale;
        Vector floor = row_floor(j, scale, u);
        if (!prescribed.empty()) {
            const auto& x = c.problem.prescribed_liquid_composition;
            if (!x || prescribed.size() != m) throw std::invalid_argument("prescribed composition uncertainty shape");
            for (std::size_t i = 0; i < m; ++i) {
                if ((*x)[i] == 0.0 && prescribed[i] != 0.0) {
                    out.cause = "prescribed composition uncertainty changes support";
                    return out;
                }
                if (!(prescribed[i] >= 0.0) || (prescribed[i] > 0.0 && prescribed[i] >= (*x)[i])) {
                    out.cause = "prescribed composition uncertainty reaches support boundary";
                    return out;
                }
            }
            for (std::size_t r = 0; r < n; ++r)
                if (c.rows[r].kind == RowKind::PrescribedComposition) {
                    const auto i = c.problem.phases[0].support[c.rows[r].index];
                    floor[r] -= std::log1p(-prescribed[i] / (*x)[i]);
                }
        }
        if (!c.reference_diagnostics.empty() || !c.solids.empty())
            out.source_reference_method = "local source-reference error projected by the defining Jacobian";
        const auto narrow = [](const auto& values) {
            return Series(values.data(), values.data() + values.size());
        };
        out.row_terms = narrow(u.terms);
        out.row_inner = narrow(u.inner);
        out.row_floor = narrow(floor);
        out.physical_scale = narrow(scale);
        out.cause.clear();
        if (plane_rows) return out;
        const auto rows = c.evaluate_at(at).values;
        out.residuals = narrow(rows);
        const auto f = [&] {
            if constexpr (std::is_same_v<Base, double>) return EquilibratedFactor(j);
            // The wide returned-point solve equilibrates J diag(h), with h already included in the floor.
            else return EquilibratedSystem<Base>(j * scale.asDiagonal());
        }();
        if (f.factored) {
            out.rank = f.lu.rank();
            out.threshold = double(f.lu.threshold());
        }
        if (f.status() != Status::Available || !floor.allFinite() || !vector(rows).allFinite()) {
            out.cause = !f.factored ? "nonfinite_defining_jacobian" : out.rank != n ? "defining_jacobian_rank" : "nonfinite_ordinates";
            return out;
        }
        Vector radius;
        if constexpr (std::is_same_v<Base, double>) {
            out.inverse_norm = matrix_norm(f.lu.inverse());
            out.condition = matrix_norm(f.scaled) * out.inverse_norm;
            const Vector rhs = f.row.cwiseProduct(vector(rows));
            const Vector d = f.solve_scaled(rhs);
            out.backward_error = f.error(core::compensated_defect(f.scaled, d, rhs), d, rhs);
            radius = f.radii(map.gradient, vector(rows), floor);
        } else {
            auto e = core::linear_error(j, vector(rows), map.gradient, floor, f.row, scale.cwiseProduct(f.column), &f.lu);
            out.inverse_norm = double(e.inverse_norm);
            out.condition = double(e.condition);
            out.backward_error = double(e.backward);
            if (!e.cause.empty()) {
                out.cause = e.cause;
                return out;
            }
            radius = std::move(e.radius);
        }
        Vector before;
        if (!internal.empty()) before = physical_projection(c, prepare(internal, true)).values;
        const auto project = [&](std::size_t i, double published, bool positive = false) {
            if (before.size()) radius[i] += positive ? log_difference(map.values[i], before[i])
                                                   : wide_math::abs(map.values[i] - before[i]);
            auto value = project_numerical_estimate(published, map.values[i], radius[i], positive, map.gradient.row(i).isZero(0.0));
            if constexpr (!std::is_same_v<Base, double>)
                if (!value.available && out.cause.empty()) out.cause = value.cause;
            radius[i] = positive ? value.chart : value.absolute;
            return value;
        };
        out.temperature = project(0, *result.temperature);
        out.pressure = project(1, *result.pressure);
        if (c.problem.loading) out.loading = project(radius.size() - 1, double(map.values[map.values.size() - 1]));
        bool domain = radius.allFinite();
        for (std::size_t p = 0; p < at.amount.size(); ++p) {
            const auto i = 2 + p * (3 + m);
            if (!c.ideal) {
                out.densities.push_back(project(i, result.molar_densities[p], true));
                const bool packed = !c.model->parameters().ideal_gas;
                const double eta = result.packing_fractions[p];
                out.packing.push_back(project(i + 1, eta, packed));
                const double error = out.packing.back().chart;
                domain &= !packed || (eta * std::exp(-error) >= policy::PACKING_FRACTION_FLOOR.value &&
                    eta * std::exp(error) <= policy::PACKING_FRACTION_CEILING.value);
                for (std::size_t q = 0; q < p; ++q)
                    if (c.problem.phases[p].kind != c.problem.phases[q].kind)
                        domain &= std::abs(result.molar_densities[p] - result.molar_densities[q]) >
                            out.densities[p].absolute + out.densities[q].absolute;
            }
            if (!c.problem.prescribed_liquid_composition) {
                out.amounts.push_back(project(i + 2, result.amounts[p]));
                domain &= out.amounts.back().absolute <= result.amounts[p];
            }
            for (std::size_t s = 0; s < m; ++s) {
                const double x = result.mole_fractions[p * m + s];
                out.composition.push_back(project(i + 3 + s, x));
                domain &= out.composition.back().absolute <= std::min(x, 1.0 - x);
            }
        }
        if (limits) limits->check();
        if (!out.cause.empty()) return out;
        out.physical_radius = double(physical_radius(c, at, radius));
        if (!domain) {
            out.cause = "unresolved_domain";
            const auto unresolved = [&](auto& e) { e.resolved = false; e.cause = out.cause; };
            unresolved(out.temperature);
            unresolved(out.pressure);
            if (c.problem.loading) unresolved(out.loading);
            for (auto* v : {&out.densities, &out.packing, &out.composition, &out.amounts})
                for (auto& e : *v) unresolved(e);
        }
    } catch (const std::exception& e) {
        rethrow_driver_defect(e);
        out.cause = e.what();
    }
    return out;
}

EquilibriumNumericalEstimates equilibrium_numerical_estimates(const CompiledSystem& c, const EquilibriumResult& result,
    const PhasePoint* prepared, bool counted, bool plane_rows, const Series& prescribed, bool replay) {
    core::CalculationWork work(counted);
    return numerical_estimates<double>(c, result, prepared, plane_rows, prescribed, replay, {}, nullptr);
}

EquilibriumNumericalEstimates equilibrium_numerical_estimates(const CompiledSystem& c, const EquilibriumResult& result,
    const std::vector<WiderScalar>& internal, const DriverLimits* limits) {
    if (limits) limits->check();
    [[maybe_unused]] const core::ScopedX87Precision precision;
    core::CalculationWork work(core::CalculationWork::active_limit() != nullptr);
    return numerical_estimates<WiderScalar>(c, result, nullptr, false, {}, false, internal, limits);
}

EquilibriumNumericalEstimates equilibrium_numerical_estimates(const HelmholtzModel& model, const EquilibriumResult& result) {
    if (result.model_identity != model.identity() || !result.declaration) throw std::invalid_argument("numerical estimate model/result mismatch");
    return equilibrium_numerical_estimates(compile_problem(model, *result.declaration), result);
}

EquilibriumNumericalEstimates equilibrium_numerical_estimates(const IdealMoleFraction& model, const EquilibriumResult& result) {
    if (result.ideal_identity != model.identity() || !result.declaration) throw std::invalid_argument("numerical estimate model/result mismatch");
    return equilibrium_numerical_estimates(compile_problem(model, *result.declaration), result);
}

// ALG-ACTIONS verification: each neighbor re-solves from `central`; a failed, coalesced or branch-changed neighbor
// is a status of every record, never a value.
std::vector<core::DifferenceCheck> solved_state_difference(const CompiledSystem& compiled, const EquilibriumResult& central,
    const std::vector<SolvedStateObservable>& observables, const SolvedStateActionDirection& d, double step, double tau, double kappa) {
    core::Scope scope("solved_state_difference");
    core::admit_difference_parameters(step, tau, kappa);
    const auto p = compiled.declaration();
    const auto zero = [](double value) { return value == 0.0; };
    const bool feed_zero = std::all_of(d.feed_amounts_mol.begin(), d.feed_amounts_mol.end(), zero);
    const bool supported = compiled.model && std::all_of(d.active_parameters.begin(), d.active_parameters.end(), zero)
        && std::all_of(d.reaction_coefficients.begin(), d.reaction_coefficients.end(),
            [&](const auto& c) { return std::all_of(c.begin(), c.end(), zero); })
        && std::all_of(d.solid_log_k.begin(), d.solid_log_k.end(), zero)
        && (zero(d.temperature_k) || !p.temperature.free) && (zero(d.pressure_pa) || !p.pressure.free)
        && std::all_of(equilibrium_targets.begin(), equilibrium_targets.end(), [&](const auto& target) {
            return (zero(d.*target.extensive_direction) || p.*target.extensive)
                && (zero(d.*target.molar_direction) || p.*target.molar);
        })
        && (feed_zero || d.feed_amounts_mol.size() == compiled.n_feed.size());
    std::vector<core::DifferenceCheck> out;
    for (const auto& o : observables) out.push_back({solved_state_observable_id(o), "unsupported_direction", {}});
    if (!supported) return out;
    const SolvedStateActionRequest request{observables, {d}};
    const auto exact = solved_state_actions(compiled, central, request);
    std::array<std::vector<double>, 2> values;
    for (std::size_t side = 0; side < 2; ++side) {
        const double h = side == 0 ? step : -step;
        auto q = p;
        q.temperature.value += h * d.temperature_k;
        q.pressure.value += h * d.pressure_pa;
        for (const auto& target : equilibrium_targets) {
            if (auto& value = q.*target.extensive) *value += h * (d.*target.extensive_direction);
            if (auto& value = q.*target.molar) *value += h * (d.*target.molar_direction);
        }
        if (!feed_zero) {  // the resolved molar feed, whatever the declared basis (design r4)
            q.feed = FeedSpec{FeedKind::Amounts, compiled.n_feed, {}, 1.0};
            for (std::size_t i = 0; i < d.feed_amounts_mol.size(); ++i) q.feed.values[i] += h * d.feed_amounts_mol[i];
        }
        const auto neighbor_system = compile_problem(*compiled.model, q);
        const auto neighbor = solve_compiled(neighbor_system, central);
        // Availability first: a failed result keeps phase_count but clears its state arrays.
        const std::string cause = !neighbor.success ? (neighbor.convergence.cause.empty()
            ? core::stop_name(neighbor.convergence.stop) : neighbor.convergence.cause)
            : neighbor.topology_event != TopologyEvent::None ? "topology_event" : "";
        bool same = cause.empty() && neighbor.phase_count == central.phase_count
            && neighbor.molar_densities.size() == central.molar_densities.size()
            && neighbor.solid_amounts.size() == central.solid_amounts.size();
        for (std::size_t i = 0; same && i < central.molar_densities.size(); ++i)
            same = std::abs(std::log(neighbor.molar_densities[i] / central.molar_densities[i])) <= policy::DENSITY_ANCHOR_LOG_WINDOW.value;
        for (std::size_t i = 0; same && i < central.solid_amounts.size(); ++i)
            same = (neighbor.solid_amounts[i] > 0.0) == (central.solid_amounts[i] > 0.0);
        if (!same) {
            for (auto& c : out) { c.status = cause.empty() ? "branch_changed" : "neighbor_unavailable"; c.cause = cause; }
            return out;
        }
        for (const auto& r : solved_state_actions(neighbor_system, neighbor, request).results) values[side].push_back(r.value.value_or(NAN));
    }
    const double eps = std::numeric_limits<double>::epsilon();  // one result per observable at each point
    for (std::size_t k = 0; k < out.size(); ++k)
        out[k] = core::difference_check(out[k].label, exact.results[k].action.value_or(NAN), values[0][k], values[1][k],
            eps * std::abs(values[0][k]), eps * std::abs(values[1][k]), step, tau, kappa);
    return out;
}

}  // namespace epcsaft::equilibrium
