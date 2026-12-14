#include "properties/helmholtz_model.hpp"
#include "properties/helmholtz_kernels.hpp"

#include "core/exact_zero_dot.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace epcsaft {

namespace {

using ActionStatus = PropertyActionStatus;
using RefStatus = NeutralReferenceStatus;
using Branch = DensityBranch;
using Diagnostic = NeutralReferenceReactionDiagnostic;
using Derivative = Diagnostic::Derivative;

// Status and message of a neutral-reference declaration; NonNeutralDeclaration when its solvent, pure reference
// species, solute ratios or reaction carry net charge.
struct DeclarationCheck final {
    NeutralReferenceStatus status = RefStatus::Available;
    std::string message;
    double solvent_mass = 0.0;
};

DeclarationCheck check_neutral_reference_declaration(const Parameters &p, const NeutralReferenceDeclaration &d,
                                                     const std::vector<double> &n) {
    const auto invalid = [](const char *cause) {
        return DeclarationCheck{RefStatus::InvalidDeclaration, cause};
    };
    const auto charged = [](const char *cause) {
        return DeclarationCheck{RefStatus::NonNeutralDeclaration, cause};
    };
    const auto count = p.component_count();
    if (!d.solvent_index || *d.solvent_index >= count || d.solute_molality_ratios.size() != count ||
        n.size() != count || !(d.standard_molality_mol_per_kg > 0) || !std::isfinite(d.standard_molality_mol_per_kg))
        return invalid("invalid neutral reference declaration");
    if (!d.species_reference.empty() && d.species_reference.size() != count) return invalid("species reference size");
    const auto s = *d.solvent_index;
    const auto mass = p.molar_mass_kg_per_mol[s];
    if (p.charge_number[s] != 0) return charged("neutral reference solvent is charged");
    if (!(mass > 0) || !std::isfinite(mass)) return invalid("neutral reference solvent has invalid molar mass");
    for (std::size_t i = 0; i < count; ++i) {
        const auto choice = d.species_reference.empty() ? SpeciesReference::InfiniteDilution : d.species_reference[i];
        if (choice != SpeciesReference::InfiniteDilution) {
            if (choice != SpeciesReference::PureGas && choice != SpeciesReference::PureLiquid)
                return invalid("species reference convention");
            if (p.charge_number[i] != 0) return charged("pure reference species is charged");
        }
        const double ratio = d.solute_molality_ratios[i];
        if (!std::isfinite(ratio) || (i == s ? ratio != 0 : ratio <= 0))
            return invalid("invalid neutral reference solute ratio");
        if (!std::isfinite(n[i])) return invalid("invalid neutral reference stoichiometry");
    }
    const std::vector<double> z(p.charge_number.begin(), p.charge_number.end());
    if (!core::exact_zero_dot(d.solute_molality_ratios, z))
        return charged("neutral reference solute ratios are not charge neutral");
    if (!core::exact_zero_dot(n, z)) return charged("neutral reference reaction is not charge neutral");
    return {RefStatus::Available, {}, mass};
}

void add_reference_work(PropertyActionDiagnostics &total, const PropertyActionDiagnostics &part, bool central = true) {
    total.add_work(part);
    core::retain_first(total.first_numerical_failure, part.first_numerical_failure);
    total.site_pivot_ratio = std::max(total.site_pivot_ratio, part.site_pivot_ratio);
    total.association_residual = std::max(total.association_residual, part.association_residual);
    total.pressure_residual = std::max(total.pressure_residual, part.pressure_residual);
    if (central) {
        total.pressure_density_derivative = part.pressure_density_derivative;
        total.site_rank = part.site_rank;
    }
}

struct Column {
    std::size_t t = 0, p = 0;
    std::optional<std::size_t> first{}, second{};
};

bool consumes(const std::vector<double> &amounts) {
    return std::any_of(amounts.begin(), amounts.end(), [](double n) { return n != 0; });
}

std::vector<double> unit(std::size_t count, std::size_t i, double value = 1) {
    std::vector<double> x(count);
    x.at(i) = value;
    return x;
}

State reference_state(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                      DensityBranch branch, std::optional<double> anchor, bool fixed) {
    auto state = properties::close_density(model, t, p, x, branch, anchor, fixed);
    if (const auto refusal =
            state.density_loop.density_reference_refusal(state.density_branch, state.molar_density, branch))
        throw DensityStructureError(*refusal);
    if (state.density_convergence && state.density_convergence->stop == core::Stop::converged_to_floor)
        throw core::ConvergenceFailure(*state.density_convergence, state.first_numerical_failure);
    if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
        throw std::runtime_error("reference state has invalid density response");
    return state;
}

double reference_pressure_error(const State &s, double rt) {
    const auto &closure = *s.density_pressure_closure;
    const double rho = s.molar_density;
    return std::abs(closure.signed_residual_pa) +
        properties::pressure_roundoff(rt, rho, rho - closure.achieved_pressure_pa / rt) +
        s.density_convergence->floor.value_or(0) * rho * rt;
}

// EqID: reference_single_insertion_taylor. The batch shares the pressure lift across insertion rows.
struct ReferencePoint {
    const HelmholtzModel &model;
    double temperature;
    const State &state;
    ReferenceTaylorBatch &batch;
    const std::vector<double> &values;

    ReferenceTaylor series(const std::vector<double> &insertion, const PressureActionDirection &direction,
                           std::size_t order, bool dilute, ReferenceTaylorError *error = nullptr) const {
        return model.reference_taylor(temperature, 1 / state.molar_density, state.composition, insertion, direction,
                                      order, dilute, error, &batch);
    }

    ResidualEnergyAction contract(const std::vector<double> &insertion, Column column, bool dilute,
                                  ReferenceTaylorError *error = nullptr) const {
        ResidualEnergyAction out;
        if (!(state.molar_density > 0) || !std::isfinite(state.molar_density) ||
            !(state.pressure_density_derivative > 0) || !std::isfinite(state.pressure_density_derivative)) {
            out.status = ActionStatus::DensityUnavailable;
            return out;
        }
        const auto [nt, np, first, second] = column;
        const auto order = nt + np + bool(first) + bool(second);
        if (order > 4) throw std::invalid_argument("reference path");
        const double pressure_scale = state.pressure_density_derivative * state.molar_density;
        const std::array slots{first, second};
        std::array<double, 2> scales{1, 1};
        for (std::size_t i = 0; i < slots.size(); ++i)
            if (slots[i])
                scales[i] = std::max(
                    model.active_parameters().at(*slots[i]).family == ParameterFamily::DielectricVolume ? 1e-3 : 1.0,
                    std::abs(values.at(*slots[i])));
        const auto paths = order ? std::size_t(1) << (order - 1) : 1;
        double sum = 0;
        for (std::size_t mask = 0; mask < paths; ++mask) {
            const auto sign = [mask](std::size_t j) {
                return j && (mask & (std::size_t(1) << (j - 1))) ? -1 : 1;
            };
            PressureActionDirection direction;
            for (std::size_t j = 0; j < nt; ++j) direction.temperature += sign(j) * temperature;
            for (std::size_t j = 0; j < np; ++j) direction.pressure += sign(nt + j) * pressure_scale;
            for (std::size_t j = 0; j < slots.size(); ++j) {
                if (!slots[j]) continue;
                const auto &parameter = model.active_parameters()[*slots[j]];
                direction.parameter.push_back({parameter.family, parameter.indices, sign(nt + np + j) * scales[j]});
            }
            if (mask && direction.temperature == 0 && direction.pressure == 0 && direction.parameter.empty()) continue;
            const auto part = series(insertion, direction, order, dilute, error);
            add_reference_work(out.diagnostics, part.diagnostics);
            out.status = part.status;
            if (out.status != ActionStatus::Available) return out;
            int weight = 1;
            for (std::size_t j = 0; j < order; ++j) weight *= sign(j);
            sum += weight * part.contraction[order];
        }
        const double scale = paths * std::pow(temperature, int(nt)) * std::pow(pressure_scale, int(np)) * scales[0] * scales[1];
        sum /= scale;
        if (error && error->cause.empty() && order == 1) {
            error->fixed[1] = error->fixed[1] / scale + std::numeric_limits<double>::epsilon() * std::abs(sum);
            error->pressure[1] /= scale;
            error->pressure_floor[1] /= scale;
        }
        if (std::isfinite(sum))
            out.action = sum;
        else
            out.status = ActionStatus::Nonfinite;
        return out;
    }

    double closed_error(const std::vector<double> &insertion, Column column, bool dilute,
                        const ReferenceTaylorError &error, PropertyActionDiagnostics &work) const {
        if (!state.density_pressure_closure || !state.density_convergence)
            throw std::runtime_error("reference pressure closure unavailable");
        // The published root may have used wider arithmetic. Cover the actual lifted pressure as well.
        const double root = reference_pressure_error(state, GAS_CONSTANT_J_PER_MOL_K * temperature);
        const double lifted = std::abs(error.pressure[0] - state.density_pressure_closure->target_pressure_pa)
                            + error.pressure_floor[0];
        if (!std::isfinite(root) || !std::isfinite(lifted))
            throw std::runtime_error("nonfinite reference pressure closure error");
        const double dp = std::max(root, lifted);
        const auto pressure_partial = [&](Column c) {
            ++c.p; // Source pressure is a coordinate here even for a fixed-pressure standard.
            const auto part = contract(insertion, c, dilute);
            work.add_work(part.diagnostics);
            if (!part.action) throw std::runtime_error("reference source pressure partial unavailable, action status " +
                                                       std::to_string(int(part.status)));
            return std::abs(*part.action);
        };
        const double cp = pressure_partial({});
        if (!column.t && !column.p && !column.first) return error.fixed[0] + cp * dp;
        const double dp1 = std::abs(error.pressure[1] - double(column.p)) + error.pressure_floor[1];
        return error.fixed[1] + pressure_partial(column) * dp + cp * dp1;
    }

    ResidualEnergyAction ionic_log_fugacity(const std::vector<double> &insertion, double pressure, Column column) const {
        auto result = contract(insertion, column, true);
        if (!result.action) return result;
        // C_i includes -ln(v_s). Subtract ln(P/(RT)) in the same pressure chart.
        const double inv_t = 1 / temperature, inv_p = 1 / pressure;
        const std::array t_shift{0.0, inv_t, -inv_t * inv_t};
        const std::array p_shift{0.0, -inv_p, inv_p * inv_p};
        const double shift = column.t && column.p ? 0.0
            : column.t || column.p ? t_shift.at(column.t) + p_shift.at(column.p)
                                   : -std::log(pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature));
        *result.action += shift;
        if (!std::isfinite(*result.action)) {
            result.action.reset();
            result.status = ActionStatus::Nonfinite;
        }
        return result;
    }
};

void validate_formula(const Parameters &p, const std::array<std::size_t, 2> &ions, const std::array<int, 2> &nu) {
    const auto [a, b] = ions;
    const auto &z = p.charge_number;
    if (a >= z.size() || b >= z.size() || a == b || nu[0] <= 0 || nu[1] <= 0)
        throw std::invalid_argument("reference requires two distinct ions and positive stoichiometry");
    if (!z[a] || !z[b] || std::int64_t(nu[0]) * z[a] + std::int64_t(nu[1]) * z[b] != 0)
        throw std::invalid_argument("reference formula must be charge neutral with two ions");
}

double solvent_kg_per_mol(const Parameters &parameters, const std::vector<double> &solvent,
                                   const std::vector<double> &x) {
    double mass = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (solvent[i] > 0) mass += x[i] * parameters.molar_mass_kg_per_mol[i];
    return mass;
}

double reference_solvent_mass(const std::vector<double> &x, const Parameters &p,
                              const std::array<std::size_t, 2> &ions, const std::array<int, 2> &nu,
                              bool require_ion_free = false) {
    validate_formula(p, ions, nu);
    const auto [a, b] = ions;
    const auto &z = p.charge_number;
    const auto &masses = p.molar_mass_kg_per_mol;
    if (x.size() != masses.size() || x.size() != z.size())
        throw std::invalid_argument("reference requires one solvent fraction per component");
    double mass = 0, sum = 0, charge = 0;
    bool has_ion = false;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!std::isfinite(x[i]) || x[i] < 0 || !std::isfinite(masses[i]) ||
            (x[i] > 0 && (!require_ion_free || z[i] == 0) && masses[i] <= 0))
            throw std::invalid_argument("invalid reference solvent fractions");
        mass += x[i] * masses[i];
        sum += x[i];
        charge += x[i] * z[i];
        has_ion = has_ion || (x[i] > 0 && z[i] != 0);
    }
    const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    if (std::abs(sum - 1) > tolerance || std::abs(charge) > tolerance)
        throw std::invalid_argument("invalid reference solvent composition or molar mass");
    if (require_ion_free && has_ion)
        throw IonicReferenceBackground("IonicReferenceBackground: infinite dilution requires an ion-free solvent");
    if (x[a] != 0 || x[b] != 0 || !(mass > 0) || !std::isfinite(mass))
        throw std::invalid_argument("invalid reference solvent composition or molar mass");
    return mass;
}

using Status = MixingStatus;
std::optional<double> log_phi(const State &s, std::size_t i) {
    return s.log_fugacity_coefficient ? (*s.log_fugacity_coefficient)[i] : std::nullopt;
}
} // namespace

void HelmholtzModel::close_reference(MixingReference &ref, double t, double p, const std::vector<double> &composition,
                                     Branch side, DensityScanCache *scan, bool sibling, bool derived) const {
    if (side == Branch::Unspecified) {
        ref.status = Status::MissingBranch;
        ref.cause = "explicit density branch required";
        return;
    }
    if (parameters_.ideal_gas && side == Branch::Liquid) {
        ref.status = Status::BranchUnavailable;
        ref.cause = "ideal gas has no liquid branch";
        return;
    }
    auto &slot = sibling ? ref.sibling : ref.state;
    try {
        slot = state_at_pressure_cached(t, p, composition, side, {}, derived, true, scan);
    } catch (const core::FluidDomainError &error) {
        ref.status = Status::BranchUnavailable;
        ref.cause = error.what();
        return;
    } catch (const std::runtime_error &error) {
        ref.status = Status::DensityUnavailable;
        ref.cause = error.what();
        return;
    }
    const auto &s = *slot;
    if (!s.density_pressure_closure->requested_tolerance_met ||
        !properties::regular_density(s.molar_density, s.pressure_density_derivative, s.density_convergence)) {
        ref.status = Status::DensityUnavailable;
        ref.cause = "pressure closure or positive regular density response unavailable";
    } else if (const auto cause = s.density_loop.density_reference_refusal(s.density_branch, s.molar_density, side)) {
        ref.status = Status::BranchUnavailable;
        ref.cause = *cause;
    } else if (side == Branch::Liquid && s.returned_density_branch() != side) {
        ref.status = Status::BranchUnavailable;
        ref.cause = "finite density search did not establish liquid identity";
    } else {
        ref.status = Status::Available;
    }
}

MixingReference HelmholtzModel::pure_reference(double t, double p, std::size_t i, Branch side,
                                               const MixingReference *endpoint) const {
    MixingReference ref;
    ref.requested = side;
    if (parameters_.charge_number.at(i) != 0) {
        ref.status = Status::ChargedSpecies;
        ref.cause = "occupied ion has no neutral pure reference";
        return ref;
    }
    const auto pure = unit(parameters_.component_count(), i);
    DensityScanCache scan;
    if (endpoint && endpoint->requested == side)
        ref = *endpoint;
    else
        close_reference(ref, t, p, pure, side, &scan);
    if (ref.status != Status::Available || ref.state->stable_root_count == 1) return ref;
    const auto other = side == Branch::Liquid ? Branch::Vapor : Branch::Liquid;
    if (endpoint && endpoint->requested == other && endpoint->status == Status::Available)
        ref.sibling = endpoint->state;
    else
        close_reference(ref, t, p, pure, other, &scan, true);
    if (ref.status != Status::Available) return ref;
    const auto selected = log_phi(*ref.state, i), alternate = log_phi(*ref.sibling, i);
    if (!selected || !alternate || !std::isfinite(*selected - *alternate) ||
        ref.state->molar_density == ref.sibling->molar_density) {
        ref.status = Status::PropertyUnavailable;
        ref.cause = "distinct pure sibling fugacity comparison unavailable";
        return ref;
    }
    ref.log_phi_gap = *selected - *alternate;
    if (*ref.log_phi_gap > solver_options().value(policy::row)) {
        ref.status = Status::UnstableReference;
        ref.cause = "selected pure branch has higher Gibbs energy than its sibling";
    }
    return ref;
}

MixingProperties HelmholtzModel::mixing_properties(double t, double p, const std::vector<double> &x, Branch branch,
                                                  const std::vector<Branch> &phases,
                                                  const std::vector<MixingQuantity> &quantities) const {
    core::Scope scope("mixing_properties");
    using Q = MixingQuantity;
    validate_composition(x);
    if (phases.size() != x.size() || quantities.empty())
        throw std::invalid_argument("mixing requires component-order pure branches and at least one quantity");
    MixingProperties out;
    out.pure.resize(x.size());
    out.mixture.requested = branch;
    close_reference(out.mixture, t, p, x, branch, nullptr);
    for (std::size_t i = 0; i < x.size(); ++i) {
        out.pure[i].requested = phases[i];
        if (x[i] != 0)
            out.pure[i] = pure_reference(t, p, i, phases[i], x == unit(x.size(), i) ? &out.mixture : nullptr);
    }
    const bool admitted = out.mixture.status == Status::Available &&
        std::all_of(out.pure.begin(), out.pure.end(), [](const auto &r) {
            return r.status == Status::Available || r.status == Status::Absent;
        });
    const double rt = GAS_CONSTANT_J_PER_MOL_K * t;
    double ideal = 0, g = 0, h = 0, v = 0, cp = 0;
    if (admitted) {
        const auto &mix = *out.mixture.state;
        for (std::size_t i = 0; i < x.size(); ++i) {
            if (x[i] == 0) continue;
            const auto &pure = *out.pure[i].state;
            const auto delta = [&](PropertyObservable q) {
                return mix.caloric(q).value_or(NAN) - pure.caloric(q).value_or(NAN);
            };
            ideal += x[i] * std::log(x[i]);
            g += x[i] * (log_phi(mix, i).value_or(NAN) - log_phi(pure, i).value_or(NAN));
            h += x[i] * delta(PropertyObservable::ResidualEnthalpy);
            cp += x[i] * delta(PropertyObservable::ResidualIsobaricHeatCapacity);
            v += x[i] * (mix.molar_volume() - pure.molar_volume());
        }
        g *= rt;
    }
    const auto read = [&](Q q) {
        switch (q) {
        case Q::ExcessGibbs: return g;
        case Q::MixingGibbs: return g + rt * ideal;
        case Q::ExcessEntropy: return (h - g) / t;
        case Q::MixingEntropy: return (h - g) / t - GAS_CONSTANT_J_PER_MOL_K * ideal;
        case Q::ExcessEnthalpy:
        case Q::MixingEnthalpy: return h;
        case Q::ExcessVolume:
        case Q::MixingVolume: return v;
        case Q::ExcessIsobaricHeatCapacity: return cp;
        }
        throw std::invalid_argument("unknown mixing quantity");
    };
    for (auto q : quantities) {
        const double value = read(q);
        if (!admitted)
            out.results.push_back({q, Status::MissingReference, {}});
        else if (!std::isfinite(value))
            out.results.push_back({q, Status::PropertyUnavailable, {}});
        else
            out.results.push_back({q, Status::Available, value});
    }
    return out;
}

struct NeutralReferenceTrace {
    std::optional<State> solvent;
    std::vector<std::optional<State>> pure;
    std::vector<std::string> causes;
    std::map<std::size_t, core::Convergence> pure_pressure_floors;
    std::string cause;

    template <class Apply> void for_insertions(const std::vector<double> &n, Apply apply) const {
        auto dilute = n;
        for (std::size_t i = 0; i < pure.size(); ++i)
            if (pure[i]) dilute[i] = 0;
        if ((pure.empty() || consumes(dilute)) && !apply(*solvent, dilute, true)) return;
        for (std::size_t i = 0; i < pure.size(); ++i)
            if (pure[i] && n[i] != 0 && !apply(*pure[i], unit(n.size(), i, n[i]), false)) return;
    }
};

namespace {

Derivative column_at(const HelmholtzModel &model, double t, const NeutralReferenceTrace &trace,
                     const std::vector<double> &n, Column column, bool fixed_pressure, ReferenceTaylorBatch &batch,
                     const std::vector<double> &values, bool errors) {
    Derivative out{column.t, column.p, column.first, column.second, {}, 0.0, {}, {}};
    if (errors) out.error = 0;
    if (fixed_pressure && column.p) return out;
    if (errors && column.t + column.p + bool(column.first) + bool(column.second) > 1) {
        out.error.reset();
        out.error_cause = "reference error unavailable above first order";
    }
    core::Scope scope("reference_column");
    try {
        trace.for_insertions(n, [&](const State &state, const std::vector<double> &insertion, bool dilute) {
            const ReferencePoint point{model, t, state, batch, values};
            ReferenceTaylorError error;
            const auto part = point.contract(insertion, column, dilute, out.error ? &error : nullptr);
            add_reference_work(out.diagnostics, part.diagnostics,
                               dilute || !out.diagnostics.pressure_density_derivative);
            out.action_status = part.status;
            if (!part.action) throw std::runtime_error("reference action status " + std::to_string(int(part.status)));
            if (!error.cause.empty()) {
                out.error.reset();
                out.error_cause = std::move(error.cause);
            } else if (out.error) {
                try {
                    *out.error += point.closed_error(insertion, column, dilute, error, out.diagnostics);
                    *out.error += std::numeric_limits<double>::epsilon() * (std::abs(*out.value) + std::abs(*part.action));
                    if (!std::isfinite(*out.error)) throw std::runtime_error("nonfinite reference error");
                } catch (const std::exception &failure) {
                    out.error.reset();
                    out.error_cause = detail::reference_failure(failure);
                }
            }
            *out.value += *part.action;
            return out.value.has_value();
        });
        if (out.value && !std::isfinite(*out.value)) throw std::runtime_error("nonfinite reference contraction");
    } catch (const std::exception &error) {
        out.value.reset();
        out.error.reset();
        out.message = detail::reference_failure(error);
    }
    return out;
}

InfiniteDilutionReference reference_record(const HelmholtzModel &model, double t, double p,
                                           const std::vector<double> &x) {
    InfiniteDilutionReference out;
    out.model = model.identity();
    out.solver_options = model.solver_options();
    out.temperature = t;
    out.pressure = p;
    out.solvent_fractions = x;
    return out;
}

void pure_solvent(InfiniteDilutionReference &out, State state, std::size_t solvent) {
    if (state.log_fugacity_coefficient) out.pure_solvent_log_fugacity = (*state.log_fugacity_coefficient)[solvent];
    out.pure_solvent_state = std::move(state);
    out.solvent_status = ActionStatus::Available;
}

std::size_t solvent_index(const std::vector<double> &x) {
    return static_cast<std::size_t>(std::max_element(x.begin(), x.end()) - x.begin());
}

} // namespace

ResidualEnergyAction reference_partial_from_state(const HelmholtzModel &model, double t, const std::vector<double> &x,
                                                  const std::vector<double> &n, std::size_t a, std::size_t b,
                                                  std::optional<std::size_t> parameter, const State &state, bool dilute,
                                                  ReferenceTaylorBatch *batch, std::optional<std::size_t> second) {
    if (!state.at(model.identity(), t, x)) {
        ResidualEnergyAction out;
        out.status = ActionStatus::DensityUnavailable;
        return out;
    }
    ReferenceTaylorBatch local(model.identity());
    const auto values = parameter || second ? model.active_parameter_values() : std::vector<double>{};
    return ReferencePoint{model, t, state, batch ? *batch : local, values}.contract(n, {a, b, parameter, second},
                                                                                    dilute);
}

std::vector<double> formula_composition(const std::vector<double> &x, const Parameters &p,
                                        const std::array<std::size_t, 2> &ions, const std::array<int, 2> &nu,
                                        double molality, const std::optional<std::vector<double>> &molalities,
                                        double *ratio) {
    // EqID: formula_unit_composition, on a one kilogram solvent basis.
    const auto [a, b] = ions;
    const auto &z = p.charge_number;
    if (!std::isfinite(molality) || molality <= 0)
        throw std::invalid_argument("invalid reference composition inputs: need finite molality > 0 (got molality " +
                                    core::optional_number(molality) + ")");
    const double mass = reference_solvent_mass(x, p, ions, nu);
    const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    auto n = x;
    double sum = 0;
    if (!molalities) {
        n[a] = nu[0] * mass * molality;
        n[b] = nu[1] * mass * molality;
        sum = mass * molality * (double(nu[0]) + nu[1]);
    } else {
        const auto &m = *molalities;
        const auto solvent = solvent_index(x);
        if (m.size() != x.size() || x[solvent] != 1 ||
            std::count(x.begin(), x.end(), 0.0) != std::ptrdiff_t(x.size() - 1))
            throw std::invalid_argument("full solute molalities require one pure solvent and one entry per component");
        if (z[solvent] != 0 || m[solvent] != 0)
            throw std::invalid_argument(
                "full solute molalities require an uncharged solvent with zero solute molality");
        double charge = 0;
        for (std::size_t i = 0; i < m.size(); ++i) {
            if (!std::isfinite(m[i]) || m[i] < 0)
                throw std::invalid_argument("full solute molalities must be finite and nonnegative");
            sum += m[i];
            charge += m[i] * z[i];
            if (i != solvent) n[i] = mass * m[i];
        }
        sum *= mass;
        const auto cation = z[a] > 0 ? 0 : 1;
        if (!std::isfinite(sum) || !std::isfinite(charge) || m[a] <= 0 || m[b] <= 0 ||
            std::abs(mass * charge / (1 + sum)) > tolerance ||
            std::abs(mass * (m[ions[cation]] - nu[cation] * molality) / (1 + sum)) > tolerance)
            throw std::invalid_argument(
                "full solute molalities must be neutral and match the selected formula cation molality");
    }
    if (ratio) *ratio = sum;
    for (auto &value : n) value /= 1 + sum;
    return n;
}

double reaction_reference_log_scale(const HelmholtzModel &model, const NeutralReferenceDeclaration &declaration,
                                    const std::vector<double> &stoichiometry) {
    const auto check = check_neutral_reference_declaration(model.parameters(), declaration, stoichiometry);
    if (check.status != RefStatus::Available) throw std::invalid_argument(check.message);
    const double solvent_mass = check.solvent_mass;
    double solute_stoichiometry = 0.0;
    const std::size_t solvent = *declaration.solvent_index;
    for (std::size_t component = 0; component < stoichiometry.size(); ++component)
        if (component != solvent) solute_stoichiometry += stoichiometry[component];
    const double scale = solute_stoichiometry * std::log(solvent_mass * declaration.standard_molality_mol_per_kg);
    if (!std::isfinite(scale)) throw std::invalid_argument("nonfinite neutral reference scale");
    return scale;
}

std::optional<std::vector<NeutralReferenceReactionDiagnostic>> HelmholtzModel::stored_references(
    const std::vector<double> &inputs, std::size_t first, std::size_t last) const {
    std::lock_guard<std::mutex> lock(cache_mutex_);
    for (const auto &[stored, result] : references_) {
        bool covers = stored.size() == inputs.size();
        for (std::size_t i = 0; covers && i < inputs.size(); ++i)
            covers = first <= i && i < last ? inputs[i] <= stored[i] : core::bitwise_equal(inputs[i], stored[i]);
        if (covers) return result;
    }
    return std::nullopt;
}

void HelmholtzModel::store_references(std::vector<double> inputs,
                                      const std::vector<NeutralReferenceReactionDiagnostic> &result) const {
    std::lock_guard<std::mutex> lock(cache_mutex_);
    if (std::any_of(references_.begin(), references_.end(), [&](const auto &stored) {
            return core::bitwise_equal(inputs, stored.first);
        })) return;
    references_.emplace_back(std::move(inputs), result);
    if (references_.size() > 256) references_.pop_front();
}

std::vector<Diagnostic> reaction_references(const HelmholtzModel &model, double t, double system_pressure,
                                            const NeutralReferenceDeclaration &declaration,
                                            const std::vector<std::vector<double>> &rows,
                                            const std::vector<ReactionReference> &references,
                                            std::size_t pressure_order, std::optional<double> anchor,
                                            std::size_t temperature_order, const std::vector<std::size_t> &parameters,
                                            std::size_t order, std::vector<std::vector<Derivative>> *species_values,
                                            const std::vector<std::size_t> &pairs, bool thermal_parameters, bool errors) {
    core::Scope scope("reaction_references");
    if (rows.size() != references.size() || order > 4)
        throw std::invalid_argument("invalid neutral reference batch size or order");
    thermal_parameters = thermal_parameters && temperature_order && !parameters.empty();
    const auto &p = model.parameters();
    const auto active = model.active_parameters().size();
    for (const auto *slots : {&parameters, &pairs})
        for (const auto slot : *slots)
            if (slot >= active) throw std::invalid_argument("reference parameter coordinate");
    const auto values = parameters.empty() && pairs.empty() ? std::vector<double>{} : model.active_parameter_values();
    std::vector<double> inputs{t, system_pressure, double(anchor.has_value()), anchor.value_or(0.0),
        double(pressure_order), double(temperature_order)};
    for (std::size_t a = 0; a < active; ++a)
        inputs.push_back(double(std::find(parameters.begin(), parameters.end(), a) != parameters.end()));
    inputs.insert(inputs.end(), {double(order), double(thermal_parameters),
        double(declaration.solvent_index.has_value()), double(declaration.solvent_index.value_or(0)),
        declaration.standard_molality_mol_per_kg, double(declaration.solute_molality_ratios.size()),
        double(declaration.species_reference.size()), double(rows.size())});
    inputs.insert(inputs.end(), declaration.solute_molality_ratios.begin(), declaration.solute_molality_ratios.end());
    for (const auto species : declaration.species_reference) inputs.push_back(double(species));
    inputs.push_back(double(pairs.size()));
    for (const auto slot : pairs) inputs.push_back(double(slot));
    for (std::size_t row = 0; row < rows.size(); ++row) {
        inputs.push_back(double(rows[row].size()));
        inputs.insert(inputs.end(), rows[row].begin(), rows[row].end());
        inputs.insert(inputs.end(), {double(references[row].reference_pressure_pa.has_value()),
            references[row].reference_pressure_pa.value_or(0.0), double(references[row].source_basis)});
    }
    inputs.insert(inputs.end(), {double(species_values != nullptr), double(errors)});
    auto stored = model.stored_references(inputs, 4, species_values ? 4 : 8 + active);
    if (stored && !species_values) return std::move(*stored);
    if (!stored) scope.probe("reference_cache_miss", 1.0);
    ReferenceTaylorBatch preparation(model.identity(), ReferenceTaylorBatch::Errors::ReactionColumns);
    const auto fill_species = [&](const std::vector<Diagnostic> &references) {
        if (!species_values) return;
        species_values->assign(references.size(), {});
        for (std::size_t i = 0; i < references.size(); ++i) {
            const auto &out = references[i];
            auto &columns = (*species_values)[i];
            columns.resize(rows[i].size());
            for (std::size_t j = 0; j < columns.size(); ++j) {
                auto &c = columns[j];
                if (out.status != RefStatus::Available) c.message = out.message;
                else if (j < out.trace->causes.size() && !out.trace->causes[j].empty()) {
                    c.message = out.trace->causes[j];
                    c.action_status = ActionStatus::DensityUnavailable;
                } else
                    c = column_at(model, t, *out.trace, unit(columns.size(), j), {}, false, preparation, values, errors);
            }
        }
    };
    if (stored) {
        fill_species(*stored);
        return std::move(*stored);
    }
    std::vector<DeclarationCheck> checks;
    const auto pressure_at = [&](std::size_t row) {
        return references[row].reference_pressure_pa.value_or(system_pressure);
    };
    for (const auto &row : rows) checks.push_back(check_neutral_reference_declaration(p, declaration, row));
    std::map<double, std::shared_ptr<NeutralReferenceTrace>> states;
    std::vector<Diagnostic> result(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto &out = result[i];
        const auto &n = rows[i];
        const double pressure = pressure_at(i);
        const bool fixed = references[i].reference_pressure_pa.has_value();
        out.solver_options = model.solver_options();
        if (!std::isfinite(t) || t <= 0 || !std::isfinite(system_pressure) || system_pressure <= 0 ||
            !std::isfinite(pressure) || pressure <= 0) {
            out.status = RefStatus::InvalidDeclaration;
            out.message = "neutral reference temperature or pressure is invalid";
            continue;
        }
        if (checks[i].status != RefStatus::Available) {
            out.status = checks[i].status;
            out.message = checks[i].message;
            continue;
        }
        auto &trace = states[pressure];
        if (!trace) {
            core::Scope closure("neutral_reference_trace");
            const auto s = *declaration.solvent_index;
            trace = std::make_shared<NeutralReferenceTrace>();
            try {
                trace->solvent =
                    properties::close_density(model, t, pressure, unit(n.size(), s), Branch::Liquid, anchor, true);
            } catch (const std::exception &error) {
                trace->cause = error.what();
            }
            for (std::size_t j = 0; trace->solvent && j < declaration.species_reference.size(); ++j) {
                const auto choice = declaration.species_reference[j];
                if (choice == SpeciesReference::InfiniteDilution || (j == s && choice == SpeciesReference::PureLiquid))
                    continue;
                if (trace->pure.empty()) {
                    trace->pure.resize(n.size());
                    trace->causes.resize(n.size());
                }
                bool consumed = species_values != nullptr;
                for (std::size_t k = i; !consumed && k < rows.size(); ++k)
                    consumed = checks[k].status == RefStatus::Available && rows[k][j] != 0 &&
                               core::bitwise_equal(pressure_at(k), pressure);
                if (!consumed) continue;
                try {
                    trace->pure[j] =
                        reference_state(model, t, pressure, unit(n.size(), j),
                                        choice == SpeciesReference::PureGas ? Branch::Vapor : Branch::Liquid, {}, true);
                } catch (const std::exception &error) {
                    if (const auto *failure = dynamic_cast<const core::ConvergenceFailure *>(&error);
                        failure && failure->record.stop == core::Stop::converged_to_floor)
                        trace->pure_pressure_floors.emplace(j, failure->record);
                    trace->causes[j] = "pure reference species " + std::to_string(j) +
                                       (choice == SpeciesReference::PureGas ? ": vapor" : ": liquid") +
                                       " branch not established by the finite search: " + error.what();
                }
            }
        }
        out.reference_pressure_pa = pressure;
        if (!trace->solvent) {
            out.status = RefStatus::DensityUnavailable;
            out.message =
                "neutral reference solvent species " + std::to_string(*declaration.solvent_index) + ": " + trace->cause;
            continue;
        }
        for (std::size_t j = 0; j < trace->causes.size(); ++j)
            if (n[j] != 0 && !trace->causes[j].empty()) {
                out.message = trace->causes[j];
                if (const auto floor = trace->pure_pressure_floors.find(j); floor != trace->pure_pressure_floors.end())
                    out.density_convergence = floor->second;
                break;
            }
        if (!out.message.empty()) {
            out.status = RefStatus::DensityUnavailable;
            continue;
        }
        if (!trace->pure.empty() &&
            references[i].source_basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution) {
            out.status = RefStatus::UnsupportedSourceBasis;
            out.message = "mixed species references require raw mole fractions; common molality is not qualified";
            continue;
        }
        bool dilute = false;
        for (std::size_t j = 0; j < n.size(); ++j) dilute |= n[j] != 0 && (trace->pure.empty() || !trace->pure[j]);
        if (const auto refusal = dilute ? properties::liquid_reference_refusal(*trace->solvent) : std::nullopt) {
            out.status = RefStatus::DensityUnavailable;
            out.message =
                "neutral reference solvent species " + std::to_string(*declaration.solvent_index) + ": " + *refusal;
            continue;
        }
        if (!properties::regular_density(trace->solvent->molar_density, trace->solvent->pressure_density_derivative,
                                         trace->solvent->density_convergence)) {
            out.status = RefStatus::DensityUnavailable;
            out.message = "neutral reference state has invalid density response";
            out.density_convergence = trace->solvent->density_convergence;
            continue;
        }
        out.trace = trace;
        out.solvent_density = trace->solvent->molar_density;
        out.density_convergence = trace->solvent->density_convergence;
        const auto column = [&](Column c) {
            out.derivatives.push_back(column_at(model, t, *trace, n, c, fixed, preparation, values, errors));
        };
        column({});
        out.diagnostics = out.derivatives.front().diagnostics;
        out.message = out.derivatives.front().message;
        if (!out.derivatives.front().value) continue;
        out.status = RefStatus::Available;
        if (temperature_order) column({1});
        if (temperature_order > 1) column({2});
        if (fixed || pressure_order) column({0, 1});
        if (fixed || pressure_order > 1) column({0, 2});
        if (fixed || (temperature_order && pressure_order > 1)) column({1, 1});
        for (const auto j : parameters) {
            column({0, 0, j});
            if (thermal_parameters) column({1, 0, j});
        }
        for (std::size_t d = 3; d <= order; ++d)
            for (std::size_t b = 0; b <= std::min(pressure_order, d); ++b)
                column({d - b, b});
        for (const auto j : parameters)
            for (std::size_t d = 2; d <= order; ++d)
                for (std::size_t b = d == 2 ? 1 : 0; b <= std::min(pressure_order, d - 1); ++b)
                    column({d - b - 1, b, j});
        for (std::size_t j = 0; j < pairs.size(); ++j)
            for (std::size_t k = j; k < pairs.size(); ++k)
                for (std::size_t d = 0; d + 2 <= std::max<std::size_t>(order, 2); ++d)
                    for (std::size_t b = 0; b <= std::min(pressure_order, d); ++b)
                        column({d - b, b, pairs[j], pairs[k]});
    }
    model.store_references(std::move(inputs), result);
    fill_species(result);
    return result;
}
SpeciesActivities species_activities(const std::vector<double> &x, const State *state,
                                     const std::vector<Derivative> &references, const Parameters *p,
                                     const NeutralReferenceDeclaration *declaration, ReferenceSourceBasis basis) {
    SpeciesActivities out;
    out.log_activities.resize(x.size());
    out.activities.resize(x.size());
    out.causes.resize(x.size());
    double scale = 0;
    if (declaration) {
        out.solvent_index = declaration->solvent_index;
        out.standard_molality_mol_per_kg = declaration->standard_molality_mol_per_kg;
        if (basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution)
            scale = std::log(p->molar_mass_kg_per_mol[*out.solvent_index] * *out.standard_molality_mol_per_kg);
    }
    for (std::size_t i = 0; i < x.size(); ++i) try {
            const auto *ref = references.empty() ? nullptr : &references.at(i);
            if (ref && !ref->value) {
                out.causes[i] = "species reference unavailable: " + ref->message;
                continue;
            }
            double log_activity = std::log(x[i]) - (out.solvent_index == i ? 0 : scale);
            if (state && x[i] != 0)
                log_activity += std::log(state->molar_density) +
                                require_component_property(state->residual_chemical_potential_over_rt.at(i)) -
                                (ref ? *ref->value : 0);
            if (std::isnan(log_activity) || log_activity == INFINITY)
                throw std::runtime_error("nonfinite log activity");
            out.log_activities[i] = log_activity;
            const double activity = state ? std::exp(log_activity) : x[i];
            if (!std::isfinite(activity) || (activity == 0 && x[i] > 0))
                throw std::runtime_error("activity exponentiation overflow or underflow");
            out.activities[i] = activity;
        } catch (const std::exception &error) {
            out.causes[i] = error.what();
        }
    return out;
}

namespace {

enum class HenryRequest { Endpoint, Full };

// EqID: henry_constant_px. One closed liquid and one pressure lift per direction for the whole probe set.
std::vector<HenryConstant> insert_probes(const HelmholtzModel &model, double t, double p,
                                         const std::vector<double> &x, std::vector<std::size_t> solutes,
                                         HenryRequest request, const std::vector<std::size_t> *activity_solutes = nullptr) {
    ReferenceTaylorBatch batch(model, x);
    const auto &z = model.parameters().charge_number;
    std::sort(solutes.begin(), solutes.end());
    if (solutes.empty() || solutes.back() >= x.size() ||
        std::adjacent_find(solutes.begin(), solutes.end()) != solutes.end() ||
        std::any_of(solutes.begin(), solutes.end(), [&](auto i) { return x[i] != 0; }))
        throw std::invalid_argument("Henry constants require distinct known solutes absent from the background");
    const auto values = request == HenryRequest::Full ? model.active_parameter_values() : std::vector<double>{};
    MixingReference background;
    if (std::any_of(solutes.begin(), solutes.end(), [&](auto i) { return z[i] == 0; }))
        model.close_reference(background, t, p, x, Branch::Liquid, nullptr, false, request == HenryRequest::Endpoint);
    std::vector<HenryConstant> result;
    result.reserve(solutes.size());
    for (const auto i : solutes) {
        auto &item = result.emplace_back();
        item.component_index = i;
        item.parameter_columns.resize(values.size());
        if (z[i]) {
            item.status = RefStatus::NonNeutralDeclaration;
            item.message = "Henry insertion requires a neutral solute";
            continue;
        }
        if (background.status != Status::Available) {
            item.status = RefStatus::DensityUnavailable;
            item.message = background.cause;
            continue;
        }
        const auto insertion = unit(x.size(), i);
        const ReferencePoint point{model, t, *background.state, batch, values};
        const auto central = point.contract(insertion, {}, false);
        if (!central.action) {
            item.message = "neutral insertion unavailable: " + std::to_string(int(central.status));
            continue;
        }
        item.raw_log_reference = central.action;
        const double rt = GAS_CONSTANT_J_PER_MOL_K * t;
        const double h = rt * std::exp(*central.action);
        if (std::isfinite(h) && h > 0) {
            item.henry_constant_px = h;
            item.status = RefStatus::Available;
        } else {
            item.message = "Henry constant transform is nonfinite or zero";
        }
        if (request == HenryRequest::Endpoint) {
            // d ln H / dP = Vbar_i / RT. Use the closed state's actual pressure defect and site floor.
            const auto &s = *background.state;
            const double dp = reference_pressure_error(s, rt);
            if (s.partial_molar_volume && s.partial_molar_volume->at(i))
                item.log_uncertainty = std::abs(*s.partial_molar_volume->at(i)) * dp / rt +
                    policy::REFERENCE_LOG_FLOOR.value * std::max(1., std::abs(*central.action - std::log(p / rt)));
            continue;
        }
        auto &pure = item.pure_liquid;
        if (!activity_solutes || std::find(activity_solutes->begin(), activity_solutes->end(), i) != activity_solutes->end())
            pure = model.pure_reference(t, p, i, Branch::Liquid);
        if (pure.status == Status::Available) {
            const auto denominator = log_phi(*pure.state, i);
            if (denominator) {
                const double log_gamma = *central.action - std::log(p / rt) - *denominator;
                if (std::isfinite(log_gamma)) item.log_gamma_infinity = log_gamma;
                const double gamma = std::exp(log_gamma);
                if (std::isfinite(gamma) && gamma > 0) item.gamma_infinity = gamma;
            } else {
                pure.status = Status::PropertyUnavailable;
                pure.cause = "pure liquid log fugacity coefficient unavailable";
            }
        }
        for (std::size_t j = 0; j < values.size(); ++j) {
            auto &column = item.parameter_columns[j];
            const auto dl = point.contract(insertion, {0, 0, j}, false);
            column.insertion_status = dl.status;
            if (!dl.action) continue;
            column.log_henry = dl.action;
            if (item.henry_constant_px && std::isfinite(h * *dl.action))
                column.henry_constant_px = h * *dl.action;
            if (!item.log_gamma_infinity) continue;
            const auto dpure = ReferencePoint{model, t, *pure.state, batch, values}.contract(insertion, {0, 0, j}, false);
            column.pure_status = dpure.status;
            if (dpure.action && std::isfinite(*dl.action - *dpure.action))
                column.log_gamma_infinity = *dl.action - *dpure.action;
        }
    }
    return result;
}

} // namespace

std::vector<HenryConstant> henry_constants(const HelmholtzModel &model, double t, double p,
                                           const std::vector<double> &x, const std::vector<std::size_t> &indices,
                                           const std::vector<std::size_t> *activity_solutes) {
    core::Scope scope("henry_constants");
    return insert_probes(model, t, p, x, indices, HenryRequest::Full, activity_solutes);
}

std::vector<SechenovSecant> sechenov(const HelmholtzModel &model, double t, double p,
                                     const std::vector<double> &solvent, const std::vector<std::size_t> &indices,
                                     const std::array<std::size_t, 2> &ions, const std::array<int, 2> &nu,
                                     double molality, std::vector<double> *brine_composition) {
    const auto &parameters = model.parameters();
    const double mass = reference_solvent_mass(solvent, parameters, ions, nu, true);
    double ratio;
    const auto brine = formula_composition(solvent, parameters, ions, nu, molality, {}, &ratio);
    if (brine_composition) *brine_composition = brine;
    const auto zero = insert_probes(model, t, p, solvent, indices, HenryRequest::Endpoint);
    const auto salt = insert_probes(model, t, p, brine, indices, HenryRequest::Endpoint);
    // The solvent mass per mole of solution falls by exactly 1/(1 + added ions per mole of solvent).
    const double zero_scale = std::log(GAS_CONSTANT_J_PER_MOL_K * t) + std::log(mass);
    const double dilution = std::log1p(ratio), brine_scale = zero_scale - dilution;
    const auto endpoint = [](const HenryConstant &h, double scale, double m) {
        SechenovEndpoint out{m, {}, h.status, h.message};
        if (h.raw_log_reference) {
            const double log_pm = *h.raw_log_reference + scale;
            if (std::isfinite(log_pm)) {
                out.log_henry_pm = log_pm;
                out.status = RefStatus::Available;
                out.message.clear();
            } else {
                out.status = RefStatus::Nonfinite;
                out.message = "nonfinite molality-scale Henry logarithm";
            }
        }
        return out;
    };
    std::vector<SechenovSecant> result;
    for (std::size_t j = 0; j < zero.size(); ++j) {
        auto &row = result.emplace_back();
        row.component_index = zero[j].component_index;
        row.salt_free = endpoint(zero[j], zero_scale, 0);
        row.brine = endpoint(salt[j], brine_scale, molality);
        if (!row.brine.log_henry_pm || !row.salt_free.log_henry_pm) continue;
        // Cancel the common RT and solvent mass before rounding either endpoint log.
        const double delta = (*salt[j].raw_log_reference - *zero[j].raw_log_reference) - dilution;
        const double k = delta / std::log(10.0) / molality;
        row.status = SechenovStatus::Nonfinite;
        if (!std::isfinite(k)) continue;
        row.candidate = k;
        if (!zero[j].log_uncertainty || !salt[j].log_uncertainty) continue;
        const double error = (*zero[j].log_uncertainty + *salt[j].log_uncertainty) / std::log(10.0) / molality;
        if (!std::isfinite(error)) continue;
        row.uncertainty = error;
        row.status = std::abs(k) > error ? SechenovStatus::Available : SechenovStatus::Unresolved;
    }
    return result;
}

NeutralReferenceReactionDiagnostic reaction_reference(const HelmholtzModel &model, double temperature,
                                                      double system_pressure,
                                                      const NeutralReferenceDeclaration &declaration,
                                                      const std::vector<double> &stoichiometry,
                                                      const ReactionReference &reference) {
    return reaction_references(model, temperature, system_pressure, declaration, {stoichiometry}, {reference}).front();
}

InfiniteDilutionReference solvent_reference(const HelmholtzModel &model, double t, double p,
                                            const std::vector<double> &x, std::optional<double> anchor) {
    auto out = reference_record(model, t, p, x);
    const auto &parameters = model.parameters();
    const auto s = solvent_index(x);
    if (std::any_of(x.begin(), x.end(), [](double a) { return !std::isfinite(a) || a < 0; })) {
        out.solvent_cause = "PureSolventUnavailable: invalid solvent fractions";
        return out;
    }
    if (x.size() != parameters.component_count() || s >= x.size() ||
        std::count(x.begin(), x.end(), 0.0) != std::ptrdiff_t(x.size() - 1) ||
        std::abs(x[s] - 1) > policy::COMPOSITION_SUM_TOLERANCE.value || parameters.charge_number[s] ||
        !std::isfinite(parameters.molar_mass_kg_per_mol[s]) || parameters.molar_mass_kg_per_mol[s] <= 0) {
        out.solvent_cause = "PureSolventUnavailable: require one neutral solvent with positive molar mass";
        return out;
    }
    try {
        const auto state = properties::close_density(model, t, p, unit(x.size(), s), Branch::Liquid, anchor);
        out.solvent_status = ActionStatus::DensityUnavailable;
        if (const auto cause = properties::liquid_reference_refusal(state))
            out.solvent_cause = "VaporSideState: pure solvent: " + *cause;
        else if (!properties::regular_density(state.molar_density, state.pressure_density_derivative,
                                              state.density_convergence))
            out.solvent_cause = "DensityUnavailable: pure solvent regularity";
        else
            pure_solvent(out, state, s);
    } catch (const std::runtime_error &error) {
        if (const auto *failure = dynamic_cast<const core::ConvergenceFailure *>(&error))
            out.solvent_convergence = failure->record;
        out.solvent_status = ActionStatus::DensityUnavailable;
        out.solvent_cause = "DensityUnavailable: pure solvent: " + std::string(error.what());
    }
    return out;
}

void validate_ionic_reference(const Parameters &parameters, const std::vector<double> &x,
                              const std::array<std::size_t, 2> &ions, const std::array<int, 2> &stoichiometry) {
    (void)reference_solvent_mass(x, parameters, ions, stoichiometry, true);
}

IonicReferencePoint::IonicReferencePoint(const HelmholtzModel &model, double t, double p, const std::vector<double> &x)
    : model_(model), temperature_(t), pressure_(p),
      state_(reference_state(model, t, p, x, Branch::Liquid, std::nullopt, false)), batch_(model.identity()) {}

double IonicReferencePoint::log_fugacity(std::size_t component, std::size_t nt, std::size_t np) {
    const auto result = ReferencePoint{model_, temperature_, state_, batch_, {}}.ionic_log_fugacity(
        unit(state_.composition.size(), component), pressure_, {nt, np});
    if (!result.action)
        throw std::runtime_error("infinite-dilution insertion unavailable: " + std::to_string(int(result.status)));
    return *result.action;
}

InfiniteDilutionReference infinite_dilution_reference(const HelmholtzModel &model, double t, double p,
                                                      const std::vector<double> &x,
                                                      const std::array<std::size_t, 2> &ions,
                                                      const std::array<int, 2> &stoichiometry,
                                                      std::optional<double> anchor) {
    core::Scope scope("infinite_dilution_reference");
    validate_ionic_reference(model.parameters(), x, ions, stoichiometry);
    auto out = reference_record(model, t, p, x);
    out.ion_indices = ions;
    out.solvent_state = reference_state(model, t, p, x, Branch::Liquid, anchor, false);
    const auto &state = *out.solvent_state;
    const auto values = model.active_parameter_values();
    ReferenceTaylorBatch batch(model.identity());
    const ReferencePoint point{model, t, state, batch, values};
    out.parameter_derivative.resize(values.size());
    for (std::size_t i = 0; i < ions.size(); ++i) {
        const auto insertion = unit(x.size(), ions[i]);
        const auto central = point.ionic_log_fugacity(insertion, p, {});
        if (!central.action)
            throw std::runtime_error("infinite-dilution insertion unavailable: " + std::to_string(int(central.status)));
        out.log_fugacity[i] = *central.action;
        out.diagnostics[i] = central.diagnostics;
        for (std::size_t j = 0; j < values.size(); ++j)
            out.parameter_derivative[j][i] = point.contract(insertion, {0, 0, j}, true);
    }
    if (std::count_if(x.begin(), x.end(), [](double f) { return f > 0; }) == 1)
        pure_solvent(out, state, solvent_index(x));
    return out;
}
SolventActivity solvent_activity(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                                 const InfiniteDilutionReference &ref, std::optional<State> finite,
                                 std::optional<double> ratio) {
    SolventActivity out;
    const auto width = model.active_parameters().size();
    out.solvent_activity_parameter_derivative.resize(width);
    out.osmotic_parameter_derivative.resize(width);
    out.parameter_status.assign(width, ActionStatus::CentralPropertyUnavailable);
    out.parameter_cause.resize(width);
    const auto refuse = [&](std::string cause, ActionStatus status = ActionStatus::CentralPropertyUnavailable) {
        out.cause = std::move(cause);
        out.status = status;
        return std::move(out);
    };
    if (ref.model != model.identity() || !core::bitwise_equal(ref.temperature, t) ||
        !core::bitwise_equal(ref.pressure, p) || !(ref.solver_options == model.solver_options()) ||
        ref.solvent_fractions.size() != x.size())
        return refuse("SolventReferenceMismatch");
    if (ref.solvent_status != ActionStatus::Available || !ref.pure_solvent_state) {
        out.state.density_convergence = ref.solvent_convergence;
        return refuse(ref.solvent_cause.empty() ? "PureSolventUnavailable: missing pure reference" : ref.solvent_cause,
                      ref.solvent_status == ActionStatus::Available ? ActionStatus::CentralPropertyUnavailable
                                                                    : ref.solvent_status);
    }
    model.validate_electroneutrality(x);
    const auto s = solvent_index(ref.solvent_fractions);
    const auto &pure = *ref.pure_solvent_state;
    if (!pure.closed_at(model.identity(), t, p, unit(x.size(), s))) return refuse("SolventReferenceMismatch");
    if (x[s] <= 0) return refuse("PureSolventUnavailable: zero solvent fraction");
    double solute = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (i != s) solute += x[i];
    const double D = ratio.value_or(solute / x[s]);
    if (D == 0) {
        out.state = pure;
        out.solvent_activity = 1;
        out.status = ActionStatus::Available;
        out.parameter_status.assign(width, ActionStatus::Available);
        out.solvent_activity_parameter_derivative.assign(width, 0);
        out.osmotic_cause = "OsmoticUndefinedPureSolvent";
        out.mole_fraction_osmotic_coefficient = core::Stop::converged_to_floor;
        out.osmotic_coefficient = core::Stop::converged_to_floor;
        return out;
    }
    try {
        if (finite && finite->closed_at(model.identity(), t, p, x) &&
            finite->log_fugacity_parameter_derivative.size() == width * x.size())
            out.state = std::move(*finite);
        else
            out.state = properties::close_density(model, t, p, x, Branch::Liquid, {});
    } catch (const std::runtime_error &error) {
        if (const auto *failure = dynamic_cast<const core::ConvergenceFailure *>(&error))
            out.state.density_convergence = failure->record;
        return refuse("DensityUnavailable: mixture: " + std::string(error.what()), ActionStatus::DensityUnavailable);
    }
    const auto &state = out.state;
    if (const auto cause = properties::liquid_reference_refusal(state))
        return refuse("VaporSideState: mixture: " + *cause);
    if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
        return refuse("DensityUnavailable: mixture regularity", ActionStatus::DensityUnavailable);
    // EqID: practical_osmotic_coefficient. Euler identity at common pressure.
    const double delta = (state.molar_density - pure.molar_density) / pure.molar_density;
    const double pressure_scale = p / (GAS_CONSTANT_J_PER_MOL_K * t * state.molar_density);
    double chemical = std::fma(-pressure_scale, delta, state.residual_helmholtz - pure.residual_helmholtz);
    const auto mu0 = require_component_property(pure.residual_chemical_potential_over_rt[s]);
    for (std::size_t i = 0; i < x.size(); ++i)
        if (i != s && x[i] > 0)
            chemical = std::fma(-x[i], require_component_property(state.residual_chemical_potential_over_rt[i]) - mu0,
                                chemical);
    const double log_activity = chemical / x[s] + std::log1p(delta) - std::log1p(D);
    const double activity = std::exp(log_activity);
    if (!std::isfinite(log_activity) || !std::isfinite(activity))
        return refuse("Nonfinite: solvent activity", ActionStatus::Nonfinite);
    out.solvent_activity = activity;
    out.status = ActionStatus::Available;
    out.parameter_status.assign(width, ActionStatus::Available);
    const bool admitted = D >= model.parameters().molar_mass_kg_per_mol[s] * policy::OSMOTIC_MOLALITY_FLOOR.value;
    out.osmotic_coefficient = core::Stop::converged_to_floor;
    out.mole_fraction_osmotic_coefficient = core::Stop::converged_to_floor;
    if (admitted) {
        out.osmotic_coefficient = -log_activity / D;
        // EqID: mole_fraction_osmotic_coefficient
        out.mole_fraction_osmotic_coefficient = -log_activity / std::log1p(solute / x[s]);
    } else
        out.osmotic_cause = "OsmoticMolalityFloor";
    for (std::size_t a = 0; a < width; ++a) {
        const auto i = s * width + a;
        const auto f = state.log_fugacity_parameter_derivative.at(i), q = pure.log_fugacity_parameter_derivative.at(i);
        if (!f || !q || !std::isfinite(*f - *q)) {
            out.parameter_status[a] = !f   ? state.component_property_status[s]
                                      : !q ? pure.component_property_status[s]
                                           : ActionStatus::Nonfinite;
            out.parameter_cause[a] = !f ? "mixture solvent fugacity column unavailable"
                                        : "pure solvent fugacity column unavailable or nonfinite";
            continue;
        }
        out.solvent_activity_parameter_derivative[a] = activity * (*f - *q);
        if (admitted) out.osmotic_parameter_derivative[a] = -(*f - *q) / D;
    }
    return out;
}

// EqID: osmotic_pressure. The solution and pure sides use the same density standard.
static OsmoticPressure solve_osmotic(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                                    std::size_t s, OsmoticRequest request, const InfiniteDilutionReference *reference,
                                    OsmoticPressure out) {
    using Outcome = OsmoticPressureStatus;
    core::Scope scope("osmotic_pressure");
    model.validate_electroneutrality(x);
    if (s >= x.size() || model.parameters().charge_number[s] || !(x[s] > 0))
        throw std::invalid_argument("osmotic pressure requires a neutral solvent with positive mole fraction");
    const auto pure = unit(x.size(), s);
    const double rt = GAS_CONSTANT_J_PER_MOL_K * t;
    out.status = Outcome::Unresolved;
    out.chemical_tolerance_j_per_mol = rt * model.solver_options().value(policy::row);
    const auto admitted = [&](const State &state) {
        if (const auto refusal = properties::liquid_reference_refusal(state)) {
            out.status = Outcome::PressureLimit;
            out.cause = *refusal;
            return false;
        }
        if (properties::regular_density(state.molar_density, state.pressure_density_derivative,
                                        state.density_convergence))
            return true;
        out.cause = state.density_convergence->cause;
        if (out.cause.empty()) out.cause = "irregular liquid density response";
        return false;
    };
    const auto endpoint = [&](State state) {
        const auto &solution = *out.solution;
        const double rho = state.molar_density;
        const double delta = require_component_property(state.residual_chemical_potential_over_rt[s]) -
                             require_component_property(solution.residual_chemical_potential_over_rt[s]);
        const double residual = rt * (delta + std::log1p((rho - solution.molar_density) / solution.molar_density)
                                      - std::log(x[s]));
        const double projected = std::abs(residual) * rho;
        if (!std::isfinite(projected)) throw std::runtime_error("nonfinite solvent chemical potential difference");
        const double limit = properties::pressure_limit(rho, rt, state.requested_pressure,
                                                         model.solver_options().value(policy::density));
        const double pi = p - state.requested_pressure;
        return OsmoticEndpoint{std::move(state), pi, residual, projected, limit};
    };
    try {
        if (!out.lower) {
            if (reference && reference->pure_solvent_state &&
                reference->pure_solvent_state->closed_at(model.identity(), t, p, pure))
                out.pure_at_solution_pressure = reference->pure_solvent_state;
            else
                out.pure_at_solution_pressure = model.state_at_pressure(t, p, pure, Branch::Liquid, {}, false, true);
            if (!admitted(*out.pure_at_solution_pressure)) return out;
            if (x == pure)
                out.solution = out.pure_at_solution_pressure;
            else {
                out.solution = model.state_at_pressure(t, p, x, Branch::Liquid, {}, false, true);
                if (!admitted(*out.solution)) return out;
            }
            out.lower = out.upper = endpoint(*out.pure_at_solution_pressure);
            out.osmotic_pressure_constant_volume = out.lower->residual_j_per_mol * out.lower->pure.molar_density;
            out.ln_solvent_activity = -out.lower->residual_j_per_mol / rt;
        }
        if (request == OsmoticRequest::ConstantVolume) {
            out.status = Outcome::ConstantVolumeOnly;
            return out;
        }
        const auto budget = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
        const double half_window = policy::DENSITY_ANCHOR_LOG_WINDOW.value / 2;
        std::size_t traversal = 0, refinement = 0, traversal_limit = budget;
        for (;;) {
            const auto &best = *out.candidate();
            const auto &anchor = best.pure;
            const double q = anchor.requested_pressure, rho = anchor.molar_density;
            const bool bracketed = out.lower->residual_j_per_mol <= 0 && out.upper->residual_j_per_mol >= 0;
            if (bracketed && std::abs(best.residual_j_per_mol) <= out.chemical_tolerance_j_per_mol &&
                best.projected_error_pa <= best.pressure_tolerance_pa) {
                out.status = Outcome::Available;
                return out;
            }
            const double correction = best.residual_j_per_mol * rho;
            double next;
            if (bracketed) {
                next = properties::safeguarded_step(out.lower->pure.requested_pressure,
                                                    out.upper->pure.requested_pressure, q - correction);
            } else {
                // Start with the tangent intercept. Expand within a half anchor window until signs differ.
                const double span = rho * anchor.pressure_density_derivative * std::expm1(half_window);
                // Separate the two pressure closure intervals even when the tangent is already within tolerance.
                const double distance = std::max(traversal ? 2 * best.projected_error_pa : best.projected_error_pa,
                                                 2 * best.pressure_tolerance_pa);
                next = q - std::copysign(std::min(distance, span), correction);
                // Lower boundary of the regular pressure interval (#469, #471), in Pa.
                constexpr double minimum_pressure = 1;
                if (correction > 0 && q <= minimum_pressure) {
                    out.status = q < p ? Outcome::NoCrossing : Outcome::PressureLimit;
                    out.cause = "lower pressure limit of the qualified pure liquid interval";
                    return out;
                }
                if (correction > 0) next = std::max(next, minimum_pressure);
            }
            if (!std::isfinite(next) || next == q ||
                (bracketed && (next == out.lower->pure.requested_pressure || next == out.upper->pure.requested_pressure))) {
                out.cause = "no representable pressure step toward the equality";
                return out;
            }
            State trial;
            auto &attempts = bracketed ? refinement : traversal;
            std::size_t step;
            for (;;) {
                if (!bracketed && traversal == traversal_limit) {
                    // Only net progress of the accepted anchor earns credit, once per half-window.
                    const double travel = std::log(rho) - std::log(out.pure_at_solution_pressure->molar_density);
                    const double forward = best.residual_j_per_mol > 0 ? -travel : travel;
                    traversal_limit = budget + static_cast<std::size_t>(std::max(0., forward) / half_window);
                }
                if (attempts >= (bracketed ? budget : traversal_limit)) {
                    const std::string reason = bracketed ? "osmotic equality refinement budget exhausted"
                                                         : "osmotic equality traversal budget exhausted";
                    out.cause = out.cause.empty() ? reason : reason + ": " + out.cause;
                    return out;
                }
                step = traversal + refinement;
                ++attempts;
                out.cause.clear();
                out.trial_pressure_pa = next;
                out.trial_closure.reset();
                try {
                    trial = model.state_at_pressure(t, next, pure, Branch::Liquid, rho, false, true);
                    out.trial_closure = trial.density_pressure_closure;
                    if (admitted(trial)) break;
                    if (out.status != Outcome::PressureLimit) return out;
                } catch (const core::ConvergenceFailure &error) {
                    if (error.record.stop != core::Stop::left_domain) throw;
                    out.cause = error.what();
                } catch (const core::FluidDomainError &error) {
                    out.cause = error.what();
                }
                // A local anchor miss can overshoot a crossing. Stay connected and charge each trial to the budget.
                scope.probe("osmotic_pressure_limit", {q, next}, step, out.cause.c_str());
                const double shorter = q + (next - q) / 2;
                if (shorter == q || shorter == next) {
                    out.status = Outcome::PressureLimit;
                    return out;
                }
                out.status = Outcome::Unresolved;
                next = shorter;
            }
            if (trial.molar_density == rho) {
                out.cause = "pressure correction retained the same density within the density closure allowance";
                return out;
            }
            auto point = endpoint(std::move(trial));
            scope.probe("osmotic_pressure_trial", {next, point.residual_j_per_mol, point.projected_error_pa}, step);
            out.trial_pressure_pa.reset();
            out.trial_closure.reset();
            const bool lower = bracketed ? point.residual_j_per_mol < 0 : next < q;
            if (!bracketed && ((best.residual_j_per_mol < 0) != (point.residual_j_per_mol < 0)))
                (lower ? out.upper : out.lower) = best;
            (lower ? out.lower : out.upper) = std::move(point);
        }
    } catch (const core::ConvergenceFailure &error) {
        if (error.record.stop == core::Stop::left_domain) out.status = Outcome::PressureLimit;
        out.cause = error.what();
    } catch (const core::FluidDomainError &error) {
        out.status = Outcome::PressureLimit;
        out.cause = error.what();
    } catch (const std::runtime_error &error) {
        out.cause = error.what();
    }
    return out;
}

OsmoticPressure osmotic_pressure(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                                 std::size_t s, OsmoticRequest request, const InfiniteDilutionReference *reference) {
    return solve_osmotic(model, t, p, x, s, request, reference, {});
}

const OsmoticPressure &OsmoticPressureChart::prepare(const HelmholtzModel &model, double t, double p,
                                                    const std::vector<double> &x, std::size_t s, OsmoticRequest request) {
    if (solvent_ != s || !closure_.solution || !closure_.solution->closed_at(model.identity(), t, p, x)) {
        closure_ = osmotic_pressure(model, t, p, x, s, request);
        solvent_ = s;
    } else if (request == OsmoticRequest::Exact && closure_.status == OsmoticPressureStatus::ConstantVolumeOnly) {
        closure_ = solve_osmotic(model, t, p, x, s, request, nullptr, std::move(closure_));
    }
    request_ = request;
    return closure_;
}

OsmoticDerivatives OsmoticPressureChart::derivatives(const HelmholtzModel &model,
    const std::vector<PressureActionDirection> &axes, bool hessian) const {
    if (!closure_.ln_solvent_activity || closure_.solution->model != model.identity())
        throw std::invalid_argument("osmotic derivatives require this model's admitted common-pressure point");
    const auto &solution = *closure_.solution;
    const auto &common = *closure_.pure_at_solution_pressure;
    const auto s = solvent_, n = axes.size();
    const double t = solution.temperature, x = solution.composition[s];
    const double r = GAS_CONSTANT_J_PER_MOL_K, rho = common.molar_density, log_a = *closure_.ln_solvent_activity;
    OsmoticDerivatives out;
    out.first.resize(n);
    if (hessian) out.second.assign(n, std::vector<OsmoticRows>(n));
    const auto checked = [](double value) -> OsmoticAction {
        if (!std::isfinite(value)) return {{}, ActionStatus::Nonfinite};
        return {value, ActionStatus::Available};
    };
    // Finish one pressure center before leasing the same model workspace for the next.
    // Keep only the solvent terms, in first then lower-triangle order.
    const auto visit = [&](const auto &apply) {
        for (std::size_t i = 0; i < n; ++i) apply(i, i, false, out.first[i]);
        if (hessian)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j <= i; ++j) apply(i, j, true, out.second[i][j]);
    };
    std::vector<OsmoticAction> sol;
    auto pure = axes;
    model.liquid_fugacity_actions(solution, [&](const auto &evaluate) {
        visit([&](auto i, auto j, bool mixed, OsmoticRows &) {
            const auto batch = mixed ? evaluate({axes[i], axes[j]}) : evaluate({axes[i]});
            const auto &solvent = batch.results[s];
            const double dx = axes[i].composition[s] / x;
            const double log_x = mixed ? -dx * (axes[j].composition[s] / x) : dx;
            sol.push_back(solvent.action ? checked(*solvent.action + log_x) : OsmoticAction{{}, solvent.status});
        });
    });
    for (auto &axis : pure) std::fill(axis.composition.begin(), axis.composition.end(), 0.);
    std::vector<double> scale_first(n);
    model.liquid_fugacity_actions(common, [&](const auto &evaluate) {
        std::size_t k = 0;
        visit([&](auto i, auto j, bool mixed, OsmoticRows &rows) {
            const auto &a = sol[k++];
            auto &[exact, cv, activity] = rows;
            const auto batch = mixed ? evaluate({pure[i], pure[j]}) : evaluate({pure[i]});
            const auto &solvent = batch.results[s];
            if (!a.action || !solvent.action) {
                cv.status = activity.status = !a.action ? a.status : solvent.status;
                return;
            }
            activity = checked(*a.action - *solvent.action);
            if (!activity.action || batch.density_status != ActionStatus::Available) {
                cv.status = !activity.action ? activity.status : batch.density_status;
                return;
            }
            // Pi_cv = -R T rho*(P) ln(a_s). Both factors move on the pure parameter path.
            double product = r * t * rho * *activity.action;
            if (!mixed) {
                scale_first[i] = r * (axes[i].temperature * rho + t * batch.density_action[0]);
                product += scale_first[i] * log_a;
            } else {
                const auto &u = out.first[i][1], &v = out.first[j][1];
                if (!u.action || !v.action) {
                    cv.status = !u.action ? u.status : v.status;
                    return;
                }
                const double scale_mixed = r * (t * batch.density_mixed_action.value()
                    + axes[i].temperature * batch.density_action[1] + axes[j].temperature * batch.density_action[0]);
                product += scale_mixed * log_a + scale_first[i] * *out.first[j][2].action
                                               + scale_first[j] * *out.first[i][2].action;
            }
            cv = checked(-product);
        });
    });
    if (request_ == OsmoticRequest::Exact && closure_.value()) {
        const auto &shifted = closure_.candidate()->pure;
        model.liquid_fugacity_actions(shifted, [&](const auto &evaluate) {
            std::size_t k = 0;
            visit([&](auto i, auto j, bool mixed, OsmoticRows &rows) {
                const auto &a = sol[k++];
                auto &pi = rows[0];
                if (!a.action) {
                    pi.status = a.status;
                    return;
                }
                if (mixed && (!out.first[i][0].action || !out.first[j][0].action)) {
                    pi.status = !out.first[i][0].action ? out.first[i][0].status : out.first[j][0].status;
                    return;
                }
                // F = ln(q phi*/RT) - ln(P x_s phi_s/RT), q = P - Pi. At first order hold
                // Pi fixed. Then lift both axes by q_i = P_i - Pi_i before taking the mixed
                // action, so the remaining unknown in either order has coefficient -v*/RT.
                const auto batch = mixed ? evaluate({pure[i], pure[j]}) : evaluate({pure[i]});
                const auto &solvent = batch.results[s];
                if (!solvent.action) {
                    pi.status = solvent.status;
                    return;
                }
                pi = checked(r * t * shifted.molar_density * (*solvent.action - *a.action));
                if (!mixed && pi.action) pure[i].pressure -= *pi.action;
            });
        });
    }
    if (hessian)
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < i; ++j) out.second[j][i] = out.second[i][j];
    return out;
}

bool InfiniteDilutionReference::matches(const HelmholtzModel &producer, double t, double p,
                                        const std::vector<double> &solvent) const {
    const auto closed = [&](const State &state) {
        return state.closed_at(producer.identity(), t, p, solvent);
    };
    return model == producer.identity() && core::bitwise_equal(temperature, t) && core::bitwise_equal(pressure, p) &&
           core::bitwise_equal(solvent_fractions, solvent) && solver_options == producer.solver_options() &&
           solvent_state && closed(*solvent_state) && (!pure_solvent_state || closed(*pure_solvent_state));
}

namespace {

using Observable = PropertyObservable;

ApparentValue measured(double value, double error) {
    if (!std::isfinite(value) || !std::isfinite(error))
        return {ActionStatus::Nonfinite, "nonfinite formula increment or error", {}, {}};
    if (std::abs(value) <= error && error > 0)
        return {ActionStatus::CentralPropertyUnavailable, "increment unresolved at endpoint and subtraction error",
                value, error};
    return {ActionStatus::Available, {}, value, error};
}

// EqID: apparent_formula_properties. This action is on extensive residual H.
// The ideal term is the same at every increment, even at the limit.
ApparentValue residual_limit(const HelmholtzModel &model, double t, double p, const State &s,
                             const std::array<std::size_t, 2> &ions, const std::array<int, 2> &nu) {
    const auto &x = s.composition;
    double value = 0;
    if (x[ions[0]] > 0 && x[ions[1]] > 0) {
        const double count = double(nu[0]) + nu[1];
        PressureActionDirection direction;
        for (double xi : x) direction.composition.push_back(-count * xi);
        for (std::size_t j = 0; j < ions.size(); ++j) direction.composition[ions[j]] += nu[j];
        const auto action = model.pressure_actions(t, p, x, Branch::Liquid, {Observable::ResidualEnthalpy},
                                                   {direction}, s.molar_density);
        if (action.density_status != ActionStatus::Available)
            return {action.density_status, action.density_message, {}, {}};
        const auto &row = action.results.front();
        if (!row.action) return {row.status, "background enthalpy action unavailable", {}, {}};
        value = count * *s.caloric(Observable::ResidualEnthalpy) + *row.action;
    } else {
        if (detail::charged_support(x, model.parameters()))
            return {ActionStatus::SupportChange, "no ionic insertion limit for changing support in brine", {}, {}};
        ReferenceTaylorBatch batch(model.identity());
        const ReferencePoint point{model, t, s, batch, {}};
        for (std::size_t j = 0; j < ions.size(); ++j) {
            const auto column = point.ionic_log_fugacity(unit(x.size(), ions[j]), p, {1, 0});
            if (!column.action) return {column.status, "ionic reference temperature action unavailable", {}, {}};
            value -= GAS_CONSTANT_J_PER_MOL_K * t * t * nu[j] * *column.action;
        }
    }
    return measured(value, 0);
}

} // namespace

ApparentProperties apparent_properties(const HelmholtzModel &model, double t, double p,
                                       const std::vector<double> &background, const std::array<std::size_t, 2> &ions,
                                       const std::array<int, 2> &nu, double increment, std::optional<double> final) {
    validate_formula(model.parameters(), ions, nu);
    const double total = std::accumulate(background.begin(), background.end(), 0.);
    if (!(total > 0 && std::isfinite(total)) || !(increment > 0 && std::isfinite(increment)) ||
        (final && !(*final > 0 && std::isfinite(*final))))
        throw std::invalid_argument("positive finite background total and formula increments required");
    auto x = background;
    for (auto &xi : x) xi /= total;
    model.validate_electroneutrality(x);
    ApparentProperties out;
    const auto close = [&](MixingReference &ref, const auto &composition) {
        ref.requested = Branch::Liquid;
        model.close_reference(ref, t, p, composition, ref.requested, nullptr);
    };
    close(out.background, x);
    const double count = double(nu[0]) + nu[1];
    const auto add = [&](MixingReference &ref, double amount) {
        auto n = background;
        for (std::size_t j = 0; j < ions.size(); ++j) n[ions[j]] += amount * nu[j];
        const double sum = total + count * amount;
        if (!std::isfinite(sum)) throw std::invalid_argument("nonfinite solution total");
        for (auto &ni : n) ni /= sum;
        close(ref, n);
    };
    add(out.solution, increment);
    if (final) add(out.diluted.emplace(), *final);

    double h = 0, cp = 0;
    ApparentValue ideal{ActionStatus::MissingThermochemistry, "missing formula thermochemistry", {}, {}};
    if (const auto &record = model.thermochemistry()) {
        ideal.status = ActionStatus::Available;
        for (std::size_t j = 0; j < ions.size(); ++j) {
            const auto &pieces = record->component_intervals[ions[j]];
            const auto *piece = ideal_interval(pieces, t);
            if (!piece) {
                ideal.status = pieces.empty() ? ActionStatus::MissingThermochemistry : ActionStatus::OutsideInterval;
                ideal.cause = "formula thermochemistry unavailable at T for component " + std::to_string(ions[j]);
                break;
            }
            try {
                const auto thermal = evaluate_ideal_correlation(piece->correlation, t, record->standard_pressure);
                h += nu[j] * thermal.h;
                cp += nu[j] * thermal.cp;
            } catch (const std::domain_error &error) {
                ideal.status = ActionStatus::Nonfinite;
                ideal.cause = error.what();
                break;
            }
        }
    }

    constexpr double formula_epsilon = std::numeric_limits<double>::epsilon();
    // Propagate pressure error and local evaluation error separately at each endpoint.
    struct Endpoint {
        ApparentValue volume, enthalpy, capacity;
    };
    const auto endpoint = [&](const MixingReference &ref, bool capacity) {
        if (ref.status != Status::Available) {
            const ApparentValue failure{ActionStatus::DensityUnavailable, ref.cause, {}, {}};
            return Endpoint{failure, failure, failure};
        }
        const auto &s = *ref.state;
        const double r = GAS_CONSTANT_J_PER_MOL_K, rt = r * t;
        const double dp = reference_pressure_error(s, rt);
        const auto operand = [&](double q, double slope, double rounding) {
            return measured(q, dp * std::abs(slope) + rounding);
        };
        const double v = s.molar_volume();
        // The published density and its reciprocal each contribute relative rounding.
        Endpoint result{operand(v, -v * v / s.pressure_density_derivative, 2 * formula_epsilon * v), {}, {}};
        std::vector<Observable> rows{Observable::ResidualEnthalpy};
        std::vector<PressureActionDirection> directions{{0, 1, std::vector<double>(x.size()), {}}};
        if (capacity) {
            rows.push_back(Observable::ResidualIsobaricHeatCapacity);
            directions.push_back({1, 0, std::vector<double>(x.size()), {}});
        }
        const auto actions = model.pressure_first_actions(t, p, s.composition, Branch::Liquid, rows,
                                                          directions, s.molar_density);
        const auto density_failure = [](const PropertyActionBatch &batch, const char *cause) -> ApparentValue {
            return {batch.density_status, batch.density_message.empty() ? cause : batch.density_message, {}, {}};
        };
        const auto caloric = [&](std::size_t i) -> ApparentValue {
            const auto value = s.caloric(rows[i]);
            if (!value) return {ActionStatus::CentralPropertyUnavailable, "endpoint residual caloric unavailable", {}, {}};
            const auto &pressure = actions.front();
            if (pressure.density_status != ActionStatus::Available)
                return density_failure(pressure, "density pressure action unavailable");
            const auto &row = pressure.results.at(i);
            if (!row.action) return {row.status, "pressure propagation unavailable", {}, {}};
            if (rows[i] == Observable::ResidualEnthalpy) {
                // H = U + (Z-1)RT uses one reciprocal, six products and one subtraction.
                constexpr double gamma8 = 8 * formula_epsilon / (1 - 8 * formula_epsilon);
                const double u = *s.caloric(Observable::ResidualInternalEnergy);
                const double floor = gamma8 * std::max(rt, std::abs(u) + std::abs(*value - u));
                return operand(*value, *row.action, std::max(floor, std::abs(*value - *row.value)));
            }
            // At fixed P and x the residual H temperature action independently evaluates Cp.
            const auto &temperature = actions[1];
            if (temperature.density_status != ActionStatus::Available)
                return density_failure(temperature, "density temperature action unavailable");
            const auto &ht = temperature.results.front();
            if (!ht.action) return {ht.status, "residual enthalpy temperature action unavailable", {}, {}};
            const auto [low, high] = std::minmax({*value, *row.value, *ht.action});
            const double cv = *s.caloric(Observable::ResidualIsochoricHeatCapacity);
            const double floor = policy::DENSITY_STRUCTURE_ROUNDOFF.value *
                (std::abs(cv) + std::abs(*value - cv + r) + r);
            return operand(*value, *row.action, std::max(floor, high - low));
        };
        result.enthalpy = caloric(0);
        if (capacity) result.capacity = caloric(1);
        return result;
    };
    const auto quotient = [&](const ApparentValue &a, const ApparentValue &b, double amount) {
        if (!a.value) return a;
        if (!b.value) return b;
        // Rearrange (N0 + count*amount)*b - N0*a to keep the added amount separate.
        const double ratio = total / amount, added = count * *b.value, delta = *b.value - *a.value;
        const double value = std::fma(ratio, delta, added);
        const double rounding = formula_epsilon *
            (std::abs(added) + 2 * std::abs(ratio * delta) + std::abs(value));
        return measured(value, ratio * (*a.subtraction_error + *b.subtraction_error) +
                               count * *b.subtraction_error + rounding);
    };
    const auto difference = [](const ApparentValue &b, const ApparentValue &a) {
        if (!a.value) return a;
        if (!b.value) return b;
        return measured(*b.value - *a.value, *a.subtraction_error + *b.subtraction_error);
    };
    const auto absolute = [&](const ApparentValue &r, double offset) {
        if (!r.value) return r;
        if (ideal.status != ActionStatus::Available) return ideal;
        return measured(*r.value + offset, *r.subtraction_error);
    };
    const bool need_cp = ideal.status == ActionStatus::Available;
    const auto a = endpoint(out.background, need_cp), b = endpoint(out.solution, need_cp);
    out.volume = quotient(a.volume, b.volume, increment);
    out.isobaric_heat_capacity = need_cp ? absolute(quotient(a.capacity, b.capacity, increment), cp) : ideal;
    const auto finite = quotient(a.enthalpy, b.enthalpy, increment);
    const auto limit = out.background.status == Status::Available
        ? residual_limit(model, t, p, *out.background.state, ions, nu) : a.enthalpy;
    out.enthalpy = absolute(finite, h);
    out.enthalpy_limit = absolute(limit, h);
    out.relative_enthalpy = difference(finite, limit);
    if (final) {
        const auto c = endpoint(*out.diluted, false);
        out.dilution_enthalpy = difference(quotient(a.enthalpy, c.enthalpy, *final), finite);
    }
    return out;
}

AqueousPH aqueous_ph(const HelmholtzModel &model, double t, double p, const std::vector<double> &x,
                     const InfiniteDilutionReference &ref, std::size_t hydrogen, std::size_t water,
                     double standard, const std::string &gauge) {
    model.validate_electroneutrality(x);
    const auto &parameters = model.parameters();
    if (gauge != "eos" || !(standard > 0 && std::isfinite(standard)))
        throw std::invalid_argument("pH requires the eos single-ion gauge and positive finite standard molality");
    if (hydrogen >= x.size() || parameters.charge_number[hydrogen] != 1 || water >= x.size() ||
        parameters.charge_number[water] != 0)
        throw std::invalid_argument("declare a monovalent hydrogen cation and neutral aqueous solvent");
    if (!ref.ion_indices || !ref.matches(model, t, p, unit(x.size(), water)) ||
        (hydrogen != (*ref.ion_indices)[0] && hydrogen != (*ref.ion_indices)[1]))
        return {ActionStatus::CentralPropertyUnavailable, "missing aqueous hydrogen-ion reference", {}, {}};
    if (x[water] == 0) return {ActionStatus::CentralPropertyUnavailable, "aqueous solvent absent", {}, {}};
    if (x[hydrogen] == 0) return {ActionStatus::CentralPropertyUnavailable, "zero hydrogen activity", 0., {}};
    MixingReference liquid;
    model.close_reference(liquid, t, p, x, Branch::Liquid, nullptr);
    if (liquid.status != Status::Available) return {ActionStatus::DensityUnavailable, liquid.cause, {}, {}};
    const NeutralReferenceDeclaration declaration{water, {}, standard, {}};
    std::vector<Derivative> references(x.size());
    const auto j = hydrogen == (*ref.ion_indices)[0] ? 0 : 1;
    references[hydrogen].value = ref.log_fugacity[j] + std::log(p / (GAS_CONSTANT_J_PER_MOL_K * t));
    const auto species = species_activities(x, &*liquid.state, references, &parameters, &declaration,
                                            ReferenceSourceBasis::CommonMolalityInfiniteDilution);
    if (!species.activities[hydrogen]) return {ActionStatus::Nonfinite, species.causes[hydrogen], {}, {}};
    // EqID: aqueous_molality_ph
    return {ActionStatus::Available, {}, species.activities[hydrogen], -*species.log_activities[hydrogen] / std::log(10.)};
}

ElectrolyteActivity electrolyte_activity(const HelmholtzModel &model, double t, double p,
                                         const std::vector<double> &solvent, const std::array<std::size_t, 2> &ions,
                                         const std::array<int, 2> &stoich, double molality,
                                         const InfiniteDilutionReference &ref, std::optional<double> anchor,
                                         const std::optional<std::vector<double>> &molalities,
                                         std::vector<double> *composition) {
    core::Scope scope("electrolyte_activity");
    if (!ref.ion_indices) throw std::invalid_argument("IonicReferenceUnavailable: solvent-only reference");
    if (*ref.ion_indices != ions)
        throw std::invalid_argument("electrolyte activity ordered ion indices do not match the reference");
    double ratio;
    auto x = formula_composition(solvent, model.parameters(), ions, stoich, molality, molalities, &ratio);
    if (!ref.matches(model, t, p, solvent))
        throw std::invalid_argument("electrolyte reference model, temperature, pressure or solvent mismatch");
    ElectrolyteActivity out;
    out.solver_options = model.solver_options();
    out.reference_solvent_fractions = solvent;
    out.state = properties::close_density(model, t, p, x, Branch::Liquid, anchor);
    if (const auto cause = properties::liquid_reference_refusal(out.state)) throw std::runtime_error(*cause);
    const auto mean = [&](const std::array<double, 2> &a) {
        return (stoich[0] * a[0] + stoich[1] * a[1]) / (double(stoich[0]) + stoich[1]);
    };
    if (!out.state.log_fugacity_coefficient) throw std::runtime_error("reference fugacity is unavailable");
    std::array<double, 2> logarithms;
    for (std::size_t i = 0; i < ions.size(); ++i) {
        logarithms[i] =
            require_component_property(out.state.log_fugacity_coefficient->at(ions[i])) - ref.log_fugacity[i];
        out.single_ion[i] = std::exp(logarithms[i]);
    }
    // EqID: molality_activity_conversion
    const double log_x = mean(logarithms);
    out.mean_ionic_mole_fraction_scale = std::exp(log_x);
    out.mean_ionic_log_molality_scale = log_x - std::log1p(ratio);
    out.mean_ionic_molality_scale = std::exp(out.mean_ionic_log_molality_scale);
    // EqID: asymmetric_ionic_scales
    const double rho = out.state.molar_density;
    out.mean_ionic_molarity_scale = out.mean_ionic_mole_fraction_scale * (ref.solvent_state->molar_density / rho);
    const double mass = solvent_kg_per_mol(model.parameters(), solvent, x);
    out.solute_molalities.resize(x.size());
    out.solute_molarities.resize(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (solvent[i] > 0) continue;
        out.solute_molalities[i] = x[i] / mass;
        out.solute_molarities[i] = rho * x[i];
        const double z = model.parameters().charge_number[i];
        out.ionic_strength_mol_per_kg += 0.5 * z * z * out.solute_molalities[i];
        out.ionic_strength_mol_per_m3 += 0.5 * z * z * out.solute_molarities[i];
    }
    if (ref.pure_solvent_state) {
        if (!molalities && molality < policy::OSMOTIC_MOLALITY_FLOOR.value)
            out.osmotic_coefficient = core::Stop::converged_to_floor;
        else {
            auto water = solvent_activity(model, t, p, x, ref, std::move(out.state), ratio);
            if (!water.solvent_activity) throw std::runtime_error(water.cause);
            out.state = std::move(water.state);
            out.osmotic_coefficient = water.osmotic_coefficient;
            for (const auto &column : water.osmotic_parameter_derivative)
                out.osmotic_parameter_derivative.push_back(require_component_property(column));
        }
    }
    const auto width = model.active_parameters().size();
    for (std::size_t a = 0; a < width; ++a) {
        const auto &partials = ref.parameter_derivative.at(a);
        auto column = partials[0].action ? partials[1] : partials[0];
        if (partials[0].action && partials[1].action) {
            std::array<double, 2> delta;
            for (std::size_t i = 0; i < ions.size(); ++i)
                delta[i] =
                    require_component_property(out.state.log_fugacity_parameter_derivative.at(ions[i] * width + a)) -
                    *partials[i].action;
            const double value = out.mean_ionic_molality_scale * mean(delta);
            if (std::isfinite(value))
                column.action = value;
            else {
                column.action.reset();
                column.status = ActionStatus::Nonfinite;
            }
        }
        out.mean_ionic_parameter_derivative.push_back(std::move(column));
    }
    if (composition) *composition = std::move(x);
    return out;
}

ElectrolyteInputAction
electrolyte_input_action(const HelmholtzModel &model, double t, double p, const std::vector<double> &solvent,
                         const std::array<std::size_t, 2> &ions, const std::array<int, 2> &stoich, double molality,
                         const InfiniteDilutionReference &ref, const ElectrolyteActivity &activity,
                         const ElectrolyteInputDirection &direction) {
    if (!ref.matches(model, t, p, solvent))
        throw std::invalid_argument("electrolyte reference model, temperature, pressure or solvent mismatch");
    if (!(activity.solver_options == model.solver_options()))
        throw std::invalid_argument("electrolyte input solver options do not match the model");
    ElectrolyteInputAction out;
    out.solver_options = model.solver_options();
    const auto refuse = [&](std::string message, ActionStatus status = ActionStatus::Nonfinite) {
        out.status = status;
        out.message = std::move(message);
        return std::move(out);
    };
    const auto sidx = solvent_index(solvent);
    if (std::count(solvent.begin(), solvent.end(), 1.0) != 1) return refuse("input actions require one pure solvent");
    const auto x = formula_composition(solvent, model.parameters(), ions, stoich, molality);
    if (!activity.state.closed_at(model.identity(), t, p, x))
        throw std::invalid_argument("electrolyte input activity state mismatch");
    const double mass = model.parameters().molar_mass_kg_per_mol[sidx], nu = double(stoich[0]) + stoich[1];
    const double s = nu * mass * molality, ds = nu * mass * direction.molality;
    const double dx = mass * direction.molality / ((1 + s) * (1 + s));
    PressureActionDirection finite{direction.temperature, direction.pressure, unit(x.size(), sidx, -nu * dx), {}};
    for (std::size_t i = 0; i < ions.size(); ++i) finite.composition[ions[i]] = stoich[i] * dx;
    const auto actions = model.pressure_actions(t, p, x, Branch::Liquid, {PropertyObservable::LogFugacityCoefficient},
                                                {finite}, activity.state.molar_density);
    core::retain_first(out.first_numerical_failure, actions.diagnostics.first_numerical_failure);
    if (actions.density_status != ActionStatus::Available) {
        out.refusal_convergence = actions.density_convergence;
        return refuse(actions.density_message, actions.density_status);
    }
    const std::array components{ions[0], ions[1], sidx};
    std::array<double, 3> gradient{};
    ReferenceTaylorBatch batch(model.identity());
    const PressureActionDirection dilute{direction.temperature, direction.pressure, {}, {}};
    for (std::size_t i = 0; i < components.size(); ++i) {
        const auto component = components[i];
        const auto found = std::find_if(actions.results.begin(), actions.results.end(),
                                        [&](const auto &action) { return action.component == component; });
        if (found == actions.results.end() || found->status != ActionStatus::Available || !found->action)
            return refuse("unavailable electrolyte log-fugacity input action",
                          found == actions.results.end() ? ActionStatus::CentralPropertyUnavailable : found->status);
        gradient[i] = *found->action;
        if (direction.temperature == 0 && direction.pressure == 0) continue;
        const auto &state = i == ions.size() ? ref.pure_solvent_state : ref.solvent_state;
        const char *cause =
            i == ions.size() ? "pure solvent input action unavailable" : "reference input action unavailable";
        if (!state) return refuse(cause);
        const auto series =
            ReferencePoint{model, t, *state, batch, {}}.series(unit(x.size(), component), dilute, 1, true);
        core::retain_first(out.first_numerical_failure, series.diagnostics.first_numerical_failure);
        if (series.status != ActionStatus::Available) return refuse(cause, series.status);
        const double offset = series.contraction[1] - direction.pressure / p + direction.temperature / t;
        gradient[i] -= offset;
        if (i < ions.size()) out.reference_column[i] = offset;
    }
    out.mean_ionic =
        activity.mean_ionic_molality_scale * ((stoich[0] * gradient[0] + stoich[1] * gradient[1]) / nu - ds / (1 + s));
    if (activity.osmotic_coefficient && std::holds_alternative<double>(*activity.osmotic_coefficient))
        out.osmotic = -(finite.composition[sidx] / x[sidx] + gradient.back() +
                        std::get<double>(*activity.osmotic_coefficient) * ds) /
                      s;
    out.status = std::isfinite(out.mean_ionic) ? ActionStatus::Available : ActionStatus::Nonfinite;
    return out;
}

} // namespace epcsaft
