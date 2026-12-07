#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"
#include "core/linear_error.hpp"
#include "core/x87_precision.hpp"

#include <Eigen/Dense>

namespace epcsaft::equilibrium {

namespace {
template <typename Base>
struct Reduction final {
    std::vector<Base> rows, jacobian;
    Base floor;
};

template <typename Base>
Reduction<Base> reduction(const std::vector<PureIsothermalValues<Base>>& phase,
    const std::vector<Base>& volume, const std::vector<Base>& u, std::size_t liquid, Base temperature) {
    const auto vapor = 1 - liquid;
    const auto& l = phase[liquid]; const auto& v = phase[vapor];
    const auto& dl = l.derivative; const auto& dv = v.derivative;
    const Base rt = Base(GAS_CONSTANT_J_PER_MOL_K) * temperature, ratio = wide_math::exp(u[vapor] - u[liquid]);
    const Base fp = (l.pressure - v.pressure) * volume[liquid] / rt;
    using Sum = std::conditional_t<std::is_same_v<Base, double>, WiderScalar, Base>;
    const Base fm = static_cast<Base>((Sum(u[liquid]) - u[vapor]) + (Sum(dl.value) - dv.value)
        - (Sum(volume[liquid]) * dl.gradient[1] - Sum(volume[vapor]) * dv.gradient[1]));
    const Base kl = l.pressure_density_derivative / rt, kv = v.pressure_density_derivative / rt;
    const Base vl = volume[liquid], vv = volume[vapor];
    const Base scale = std::max(1 + wide_math::abs(vl * dl.gradient[1]) + ratio * (1 + wide_math::abs(vv * dv.gradient[1])),
        wide_math::abs(u[liquid] - u[vapor]) + wide_math::abs(dl.value) + wide_math::abs(dv.value)
            + wide_math::abs(vl * dl.gradient[1]) + wide_math::abs(vv * dv.gradient[1]));
    Reduction<Base> out{{fp, fm}, {kl - fp, -ratio * kv, kl, -kv},
        std::numeric_limits<Base>::epsilon() * scale + std::max(vl * dl.gradient_floor + ratio * vv * dv.gradient_floor,
            vl * dl.gradient_floor + vv * dv.gradient_floor)};
    if (liquid != 0) { std::swap(out.jacobian[0], out.jacobian[1]); std::swap(out.jacobian[2], out.jacobian[3]); }
    return out;
}

template <typename Base>
struct ReducedCorrection final {
    using Vector = Eigen::Matrix<Base, 2, 1>;
    Vector delta;
    Base inverse, condition;
    explicit ReducedCorrection(const std::vector<Base>& jacobian, const std::vector<Base>& values, std::optional<core::NumericalRank>& rank, const std::vector<Base>& point) {
        using Matrix = Eigen::Matrix<Base, 2, 2>;
        const Matrix j = Eigen::Map<const Eigen::Matrix<Base, 2, 2, Eigen::RowMajor>>(jacobian.data());
        const Vector f(values[0], values[1]);
        if (!j.allFinite() || !f.allFinite()) throw std::runtime_error("one-component two-density nonfinite rows/Jacobian");
        const Vector columns = j.cwiseAbs().colwise().maxCoeff().transpose().unaryExpr(
            [](Base v) { return v > 0.0 ? 1.0 / v : 1.0; });
        const Matrix column_scaled = j * columns.asDiagonal();
        const Vector rows = column_scaled.cwiseAbs().rowwise().maxCoeff().unaryExpr(
            [](Base v) { return v > 0.0 ? 1.0 / v : 1.0; });
        const Eigen::FullPivLU<Matrix> lu(rows.asDiagonal() * column_scaled);
        rank = core::numerical_rank(lu, "reduced");
        if (rank->rank != 2) {
            core::observe_conditioning(*rank, {"reduced_saturation", "", "1", "rank_only", "rank_deficient"},
                narrow_values(point.begin(), point.end()));
            throw std::runtime_error("one-component two-density reduced-Jacobian rank");
        }
        delta = columns.asDiagonal() * lu.solve(-(rows.asDiagonal() * f));
        if (!delta.allFinite()) throw std::runtime_error("one-component two-density nonfinite direction");
        Vector sums = Vector::Zero(columns.size());
        for (std::ptrdiff_t i = 0; i < columns.size(); ++i) {
            const Vector rhs = Vector::Unit(columns.size(), i);
            sums += (columns.asDiagonal() * lu.solve(rows.asDiagonal() * rhs)).cwiseAbs();
        }
        inverse = sums.maxCoeff();
        condition = j.cwiseAbs().rowwise().sum().maxCoeff() * inverse;
    }
};

template <typename Point, typename Base>
void observe_correction(EquilibriumResult& result, const Point& at, const ReducedCorrection<Base>& step,
    const std::vector<Base>& point, std::size_t refinements = 0, Base displacement = 0) {
    const Base norm = maximum_abs(at.rows);
    const auto& d = result.linear_solve_diagnostics.emplace(LinearSolveDiagnostics{
        "one_component_two_density_reduction", "", double(norm), double(at.floor), double(step.inverse), double(step.condition),
        double(step.inverse * (norm + at.floor) + displacement), std::numeric_limits<Base>::digits, refinements, "last_linearization"});

    core::NumericalRank rank{"log_density", 2, 2, 0};
    core::ConditioningObservation observation{d.system, "", "infinity", "componentwise_inverse_action"};
    observation.precision_bits = d.precision_bits; observation.iteration = result.iterations;
    if (result.declaration) observation.controls = {result.declaration->temperature.value, result.declaration->pressure.value};
    observation.condition = d.condition_estimate; observation.error = d.forward_error_estimate;
    observation.criterion = policy::TWO_DENSITY_FORWARD_ERROR.name; observation.criterion_value = policy::TWO_DENSITY_FORWARD_ERROR.value;
    observation.available = std::isfinite(d.condition_estimate); observation.cause = observation.available ? "" : "nonfinite_inverse";
    core::observe_conditioning(rank, std::move(observation));
    core::retain_rank(result.rank_records, rank, narrow_values(point.begin(), point.end()));
}

// Serve the same damped step from each precision while leaving the domain and failure policy to the caller.
template <typename Base, typename Evaluate, typename Admit>
NewtonTrial reduced_step(std::vector<Base>& logs, const ReducedCorrection<Base>& correction, Base norm, bool final,
    const Evaluate& evaluate, const Admit& admit) {
    return damped_newton_step(logs, correction.delta, norm, [&](Base damping, std::uint32_t, const auto& coordinates, const auto& contracts) {
        if (final && damping != 1.0) return NewtonTrial::Stop;
        auto trial = coordinates(damping);
        auto candidate = evaluate(trial);
        if (!candidate || !admit(*candidate, trial, [&](const auto& rows) { return final || contracts(maximum_abs(rows)); }))
            return NewtonTrial::Refused;
        logs = std::move(trial);
        return NewtonTrial::Accepted;
    }, false);
}

}  // namespace

bool one_component_two_density_eligible(const CompiledSystem& c) {
    if (c.ideal || !c.model || c.model->parameters().ideal_gas || !newton_eligible(c)
        || c.model->parameters().component_count() != 1 || c.problem.source_reference
        || !c.problem.solids.empty() || c.problem.temperature.free || !c.problem.temperature.is_positive()
        || !c.problem.pressure.free) return false;
    return c.problem.phases[0].support == std::vector<std::size_t>{0}
        && c.problem.phases[1].support == std::vector<std::size_t>{0};
}

namespace {

// EqID one_component_two_density: eliminate normalization, feed, P and the common chemical multiplier.
OneComponentTwoDensityPoint evaluate_one_component_two_density_point(const CompiledSystem& c, const std::vector<double>& u,
    std::optional<core::Convergence>* first, const PhasePoint* layout, std::optional<double> log_coefficient) {
    if (u.size() != 2) throw std::invalid_argument("one-component two-density point requires two log densities");
    if (!std::all_of(u.begin(), u.end(), [](double v) { return std::isfinite(v); }))
        throw core::FluidDomainError("nonfinite pure log densities");
    const auto liquid = c.problem.phases[0].kind == PhaseKind::Liquid ? 0U : 1U, vapor = 1U - liquid;
    if (!(u[liquid] > u[vapor])) throw std::domain_error("one-component two-density density ordering");
    if (!log_coefficient) log_coefficient = std::log(c.model->packing_fraction_coefficient(c.problem.temperature.value, {1.0}));
    OneComponentTwoDensityPoint out;
    if (!layout) {
        auto point = c.generic_point();
        for (std::size_t p = 0; p < 2; ++p) {
            const auto& phase = c.shape[p];
            point[phase.x.front()] = 0.0;
            if (phase.amount) point[*phase.amount] = c.feed_total;
            point[phase.volume] = *log_coefficient + u[p];
        }
        out.phase = c.prepare(point, true, first);
    } else {
        out.phase = *layout;
        auto& at = out.phase;
        at.parameter_standard = {}; at.energy_actions.clear();
        for (std::size_t p = 0; p < 2; ++p) {
            core::AssociationObservations phase_observations(p);
            at.point[at.shape[p].volume] = *log_coefficient + u[p];
            at.eta[p] = std::exp(at.point[at.shape[p].volume]);
            if (c.log_packing_unbounded() && !admitted_packing_fraction(at.eta[p]))
                throw core::FluidDomainError("packing fraction outside the fluid domain");
            at.volume[p] = at.packing[p].coefficient / at.eta[p];
            // The layout belongs to this attempt at fixed model, temperature and unit amount.
            if (at.volume[p] == layout->volume[p] && c.model->parameters().site_component.empty()) continue;
            at.pure[p] = c.model->pure_isothermal(at.temperature, at.volume[p]);
            if (first) core::retain_first(*first, at.pure[p].derivative.first_numerical_failure);
            at.derivative[p] = at.pure[p].derivative;
        }
    }
    auto& at = out.phase;
    const auto& v = at.pure[vapor];
    auto reduced = reduction(at.pure, at.volume, u, liquid, at.temperature);
    out.rows = std::move(reduced.rows); out.jacobian = std::move(reduced.jacobian); out.floor = reduced.floor;
    at.pressure = at.point[c.primal_size - 1] = v.pressure;
    at.point[c.primal_size] = v.chemical_potential_over_rt + at.standard.derivative[0][0];
    return out;
}

void retain_phase_pressures(const CompiledSystem& compiled, EquilibriumResult& result, const PhasePoint* prepared = nullptr) {
    for (std::size_t p = 0; p < result.molar_densities.size(); ++p) {
        const double volume = 1.0 / result.molar_densities[p];
        if (prepared && volume == prepared->volume[p] && compiled.model->parameters().site_component.empty())
            result.phase_pressures.push_back(prepared->pure[p].pressure);
        else {
            const auto pure = compiled.model->pure_isothermal(*result.temperature, volume);
            core::retain_first(result.first_numerical_failure, pure.derivative.first_numerical_failure);
            result.phase_pressures.push_back(pure.pressure);
        }
    }
}

}  // namespace

OneComponentTwoDensityPoint one_component_two_density_point(const CompiledSystem& c, const std::vector<double>& u,
    std::optional<core::Convergence>* first, const PhasePoint* layout, std::optional<double> log_coefficient) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    return evaluate_one_component_two_density_point(c, u, first, layout, log_coefficient);
}

EquilibriumResult one_component_two_density_attempt(const CompiledSystem& c, const std::vector<double>& initial,
    const EquilibriumResult& structural, core::Scope& scope, const DriverLimits* limits) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    core::AssociationObservations observations;
    auto result = structural;
    result.message = "one-component two-density initialization";
    result.convergence.residual = std::numeric_limits<double>::quiet_NaN();
    const auto retain = [&](const std::exception& error) {
        core::retain_failure(result.first_numerical_failure, error, "one-component two-density attempt");
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) {
            result.terminal_numerical_failure = failure->record;
            if (failure->record.rank) core::retain_rank(result.rank_records, *failure->record.rank);
        }
    };
    try {
        const double log_c = std::log(c.model->packing_fraction_coefficient(c.problem.temperature.value, {1.0}));
        std::vector<double> u{initial[c.shape[0].volume] - log_c, initial[c.shape[1].volume] - log_c};
        const std::size_t liquid = c.problem.phases[0].kind == PhaseKind::Liquid ? 0 : 1;
        const std::size_t vapor_phase = 1 - liquid;
        std::optional<PhasePoint> layout;
        // The fluid domain on the coordinate vector alone; the wider-precision lift fills only .point.
        const auto inside = [&](const std::vector<double>& point) {
            return all_numeric(point) && point[c.primal_size - 1] > 0.0 && std::all_of(c.shape.begin(), c.shape.end(),
                [&](const auto& phase) { return admitted_packing_fraction(std::exp(point[phase.volume])); });
        };
        const auto evaluation_started = [&] {
            if (limits) {
                limits->check();
                if (!limits->spend(limits->evaluations, limits->evaluation_cap)) throw std::runtime_error("one-component two-density evaluation budget");
            }
            ++result.evaluations;
        };
        const auto evaluate = [&](const std::vector<double>& logs) {
            evaluation_started();
            auto point = evaluate_one_component_two_density_point(c, logs, &result.first_numerical_failure, layout ? &*layout : nullptr, log_c);
            if (!layout) layout = point.phase;
            return point;
        };
        const auto full_evaluate = [&](const PhasePoint& phase) {
            auto rows = c.evaluate_at(phase);
            auto& record = result.last_full_evaluation.emplace();
            retain_endpoint_rows(c, phase, std::move(rows), result, record);
            core::stopping_criterion(record, c.problem.solver_options, policy::row);
            record.iterations = result.iterations; record.evaluations = result.evaluations;
            record.stop = core::classify(record.residual, *record.criterion, record.floor,
                record.contraction, false, record.amplification);
        };
        auto at = evaluate(u);
        {  // One ideal-vapor substitution, ln rho_V += ln f_L - ln f_V; kept only if admitted and lower.
            auto trial = u;
            trial[vapor_phase] += at.rows[1];
            try {
                auto candidate = evaluate(trial);
                if (inside(candidate.phase.point) && maximum_abs(candidate.rows) < maximum_abs(at.rows)) {
                    u = std::move(trial);
                    at = std::move(candidate);
                }
            } catch (const std::exception& error) { rethrow_driver_defect(error); retain(error); }
        }
        const double tolerance = c.problem.solver_options.value(policy::row);
        bool polishing = false;
        double polish_residual = std::numeric_limits<double>::infinity();
        for (std::size_t step = 0; step < static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value); ++step) {
            if (limits && (limits->expired() || limits->iterations_spent()))
                throw std::runtime_error("one-component two-density iteration/elapsed budget");
            full_evaluate(at.phase);
            polishing = polishing || result.last_full_evaluation->residual <= tolerance;
            const bool final = polishing;
            const ReducedCorrection<double> correction(at.jacobian, at.rows, result.last_rank, u);
            const auto& delta = correction.delta;
            scope.observe([&] {
                using Matrix = Eigen::Matrix<double, 2, 2, Eigen::RowMajor>;
                const double forward = core::polish_forward_bound(Eigen::Map<const Matrix>(at.jacobian.data()),
                    Eigen::Map<const Eigen::Vector2d>(at.rows.data()), delta, Eigen::Vector2d::Ones().eval());
                scope.probe("one_component_two_density_correction", {delta.lpNorm<Eigen::Infinity>(), forward,
                    policy::EQUILIBRIUM_POLISH_CORRECTION.value}, step);
            });
            ++result.iterations;
            if (limits) ++limits->consumed;
            std::string cause = "one-component two-density contraction";
            const auto evaluate_trial = [&](const auto& trial) -> std::optional<OneComponentTwoDensityPoint> {
                try { return evaluate(trial); }
                catch (const std::exception& error) {
                    rethrow_driver_defect(error); retain(error); cause = error.what();
                    return std::nullopt;
                }
            };
            const auto admit_trial = [&](auto& candidate, const auto&, const auto& contracts) {
                if (!inside(candidate.phase.point)) { cause = "one-component two-density bounds"; return false; }
                if (!contracts(candidate.rows)) return false;
                at = std::move(candidate);
                return true;
            };
            if (reduced_step(u, correction, maximum_abs(at.rows), final, evaluate_trial, admit_trial) != NewtonTrial::Accepted)
                throw std::runtime_error(cause);
            if (!final) continue;
            const ReducedCorrection<double> estimate(at.jacobian, at.rows, result.last_rank, u);
            observe_correction(result, at, estimate, u);
            scope.probe("one_component_two_density_error", {estimate.inverse, result.linear_solve_diagnostics->forward_error_estimate, at.floor});
            const double achieved = maximum_abs(at.rows);
            const bool contracting = achieved < polish_residual;
            polish_residual = achieved;
            if (estimate.delta.lpNorm<Eigen::Infinity>() > policy::EQUILIBRIUM_POLISH_CORRECTION.value
                && achieved > at.floor && contracting) continue;
            if (result.linear_solve_diagnostics->forward_error_estimate > policy::TWO_DENSITY_FORWARD_ERROR.value
                || estimate.delta.lpNorm<Eigen::Infinity>() > policy::TWO_DENSITY_FORWARD_ERROR.value) {
                if constexpr (std::numeric_limits<WiderScalar>::digits <= std::numeric_limits<double>::digits) {
                    result.linear_solve_diagnostics->reason = "WiderScalar has no additional significand bits";
                } else {
                    using Wide = WiderScalar;
                    std::vector<Wide> logs{Wide(u[0]), Wide(u[1])};
                    const Wide temperature = c.problem.temperature.value;
                    const auto wide_evaluate = [&](const std::vector<Wide>& values) {
                        core::Scope extended("one_component_two_density_extended_evaluate");
                        if (!(values[liquid] > values[vapor_phase])) throw std::runtime_error("one-component two-density density ordering");
                        evaluation_started();
                        std::vector<Wide> volume; std::vector<PureIsothermalValues<Wide>> phases;
                        for (Wide value : values) {
                            core::AssociationObservations phase_observations(phases.size());
                            volume.push_back(1 / wide_math::exp(value));
                            phases.push_back(c.model->pure_isothermal(temperature, volume.back()));
                            core::retain_first(result.first_numerical_failure, phases.back().derivative.first_numerical_failure);
                        }
                        return std::pair{reduction(phases, volume, values, liquid, temperature), std::move(phases[vapor_phase])};
                    };
                    const auto lift = [&](const std::vector<Wide>& values, const PureIsothermalValues<Wide>& vapor) {
                        auto point = at.phase.point;
                        for (std::size_t p = 0; p < 2; ++p) point[c.shape[p].volume] = double(Wide(log_c) + values[p]);
                        point[c.primal_size - 1] = double(vapor.pressure);
                        point[c.primal_size] = double(vapor.chemical_potential_over_rt + Wide(at.phase.standard.derivative[0][0]));
                        return point;
                    };
                    auto [wide, vapor] = wide_evaluate(logs);
                    std::size_t refinements = 0;
                    for (;;) {
                        if (result.iterations >= static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value)
                            || (limits && (limits->expired() || limits->iterations_spent())))
                            throw std::runtime_error("one-component two-density extended iteration/elapsed budget");
                        const ReducedCorrection<Wide> correction(wide.jacobian, wide.rows, result.last_rank, logs);
                        const Wide norm = maximum_abs(wide.rows);
                        const bool final_wide = norm <= Wide(tolerance);
                        ++result.iterations;
                        ++refinements;
                        if (limits) ++limits->consumed;
                        const auto admit_wide = [&](auto& candidate, const auto& trial, const auto& contracts) {
                            if (!inside(lift(trial, candidate.second)) || !contracts(candidate.first.rows)) return false;
                            std::tie(wide, vapor) = std::move(candidate);
                            return true;
                        };
                        if (reduced_step(logs, correction, norm, final_wide,
                            [&](const auto& trial) { return std::optional{wide_evaluate(trial)}; }, admit_wide) != NewtonTrial::Accepted)
                            throw std::runtime_error("one-component two-density extended contraction/bounds");
                        const ReducedCorrection<Wide> next(wide.jacobian, wide.rows, result.last_rank, logs);
                        observe_correction(result, wide, next, logs, refinements);
                        const Wide achieved = maximum_abs(wide.rows);
                        const Wide error = next.inverse * (achieved + wide.floor);
                        const Wide correction_norm = next.delta.template lpNorm<Eigen::Infinity>();
                        if (!final_wide || achieved > Wide(tolerance)
                            || !((correction_norm <= policy::EQUILIBRIUM_POLISH_CORRECTION.value && error <= policy::EQUILIBRIUM_POLISH_CORRECTION.value)
                                || (achieved <= wide.floor && correction_norm <= next.inverse * wide.floor))) continue;
                        if (!(logs[liquid] - logs[1 - liquid] > 2 * error)) throw std::runtime_error("one-component two-density unresolved density intervals");
                        if (limits && !limits->spend(limits->evaluations, limits->evaluation_cap)) throw std::runtime_error("one-component two-density evaluation budget");
                        ++result.evaluations;
                        at.phase = c.prepare(lift(logs, vapor), true, &result.first_numerical_failure);
                        std::vector<Wide> exported; Wide displacement = 0;
                        for (std::size_t p = 0; p < 2; ++p) {
                            exported.push_back(wide_math::log(Wide(1.0 / at.phase.volume[p])));
                            displacement = std::max(displacement, wide_math::abs(exported.back() - logs[p]));
                        }
                        const auto output = wide_evaluate(exported).first;
                        const ReducedCorrection<Wide> output_step(output.jacobian, output.rows, result.last_rank, exported);
                        observe_correction(result, output, output_step, exported, refinements, displacement);
                        break;
                    }
                }
            }
            full_evaluate(at.phase);
            core::Convergence& convergence = result.convergence;
            convergence = *result.last_full_evaluation;
            result.requested_tolerance_met = convergence.residual <= tolerance;
            result.candidate = convergence.stop == core::Stop::converged && inside(at.phase.point) ? Candidate::Admitted : Candidate::Refused;
            result.message = core::describe(convergence);
            result.solver_status = "NEWTON_CONVERGED";
            result.constraint_multipliers.assign(c.rows.size(), 0.0);
            scope.finish(convergence);
            result = publish_candidate(c, at.phase, std::move(result), scope, limits);
            if (result.success) {
                const auto branch = check_density_branches(c, result, {}, true, scope, limits);
                if (!branch.accepted) {
                    core::retain_failure(result.first_numerical_failure, branch.message, "one-component two-density admission");
                     result.message = branch.message; refuse(result);
                }
            }
            if (result.has_state()) {
                result.linear_solve_diagnostics->point_kind = "endpoint";
                for (auto& r : result.rank_records) if (r.basis == "log_density") r.observation.point_kind = "endpoint";
                retain_phase_pressures(c, result, &at.phase);
            }
            observations.merge(result.rank_records); return result;
        }
        result.message = "one-component two-density iteration budget";
    } catch (const std::exception& error) { rethrow_driver_defect(error); retain(error); result.message = error.what(); }
    scope.probe("one_component_two_density_rejected", {static_cast<double>(result.iterations), static_cast<double>(result.evaluations)}, 0, result.message.c_str());
    if (result.last_rank) core::retain_rank(result.rank_records, *result.last_rank);
    if (result.linear_solve_diagnostics) result.linear_solve_diagnostics->reason = "rejected attempt: " + result.message;
    core::retain_failure(result.first_numerical_failure, result.message, "one-component two-density refusal");
    refuse(result);
    observations.merge(result.rank_records); return result;
}

EquilibriumResult solve_saturation(const CompiledSystem& compiled) {
    core::Scope scope("solve_saturation");
    if (!one_component_two_density_eligible(compiled) || std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE"))
        return solve_compiled(compiled);
    auto result = structural_result(compiled, scope);
    // The exact two-density equations can remain regular when the full generic Jacobian loses rank.
    try { result = continue_compiled(compiled, {}, scope, nullptr, {}, false, result); }
    catch (const std::exception& error) {
        rethrow_driver_defect(error);
        result.failure = std::current_exception();
    }
    if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
        core::retain_failure(result.first_numerical_failure, error,
            result.rejected_reduction ? "saturation continuation" : "saturation initialization");
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.terminal_numerical_failure = failure->record;
        if (!result.last_full_evaluation) result.convergence.residual = std::numeric_limits<double>::quiet_NaN();
        result.message = error.what();
        refuse(result);
    });
    if (!result.success) result = recover_from_source(compiled, std::move(result));
    if (result.has_state() && result.phase_pressures.empty()) retain_phase_pressures(compiled, result);
    return result;
}

}  // namespace epcsaft::equilibrium
