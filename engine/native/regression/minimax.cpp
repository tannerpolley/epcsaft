#include "regression/pareto.hpp"
#include "equilibrium/ipopt.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>
#include <new>
#include <stdexcept>

namespace epcsaft::regression {

// EqID: pareto_scalarization. Both fits and sweep evaluations publish unweighted residuals.
static std::vector<double> group_costs(const FitRequest& request, const ObjectiveGroups& groups,
    const std::vector<double>& residuals) {
    std::vector<double> f(groups.size());
    for (std::size_t k = 0; k < groups.size(); ++k) {
        for (const auto i : groups[k]) {
            const double z = std::sqrt(request.weights[i]) * residuals[i];
            f[k] += z * z;
        }
        f[k] *= 0.5;
    }
    return f;
}

bool ParetoScalarization::assemble(const FitRequest& request, const ObservationEvaluation& rows,
    const double* x, bool columns, MinimaxResult& out) {
    const auto* eps = std::get_if<EpsilonConstraint>(&method);
    const auto* cheb = std::get_if<AugmentedChebyshev>(&method);
    const auto u = request.coordinates.coordinates.size(), n = u + (cheb != nullptr);
    f = group_costs(request, groups, rows.residuals);
    normalized.resize(f.size());
    out.values.clear();
    objective = cheb ? x[u] : 0.0;
    if (columns) {
        gradient.assign(n, 0.0);
        if (cheb) gradient[u] = 1.0;
        out.jacobian.assign(n * (groups.size() - (eps != nullptr)), 0.0);
    }
    for (std::size_t k = 0; k < groups.size(); ++k) {
        normalized[k] = (f[k] - ideal[k]) / scales[k];
        const bool primary = eps && k == eps->primary;
        const double weight = cheb ? cheb->weights[index][k] : 1.0;
        const double coefficient = cheb ? cheb->augmentation * weight : double(primary);
        const auto r = out.values.size();
        if (primary) objective = f[k] / scales[k];
        else if (cheb) {
            objective += coefficient * normalized[k];
            out.values.push_back(weight * normalized[k] - x[u]);
            if (columns) out.jacobian[r * n + u] = -1.0;
        } else out.values.push_back(normalized[k] - eps->levels[index]);
        if (!columns) continue;
        for (std::size_t c = 0; c < u; ++c) {
            double action = 0.0;
            for (const auto i : groups[k]) {
                const double w = std::sqrt(request.weights[i]);
                action += (w * rows.residuals[i]) * (w * rows.residual_optimizer_gradient[i * u + c]);
            }
            const double scaled = action / scales[k];
            gradient[c] += coefficient * scaled;
            if (!primary) out.jacobian[r * n + c] = weight * scaled;
        }
    }
    return std::isfinite(objective) && all_finite(normalized) && all_finite(out.values)
        && (!columns || (all_finite(gradient) && all_finite(out.jacobian)));
}

void classify_pareto(std::vector<ParetoPoint>& points, double tolerance) {
    for (std::size_t i = 0; i < points.size(); ++i) {
        auto& p = points[i];
        p.ideal_improved = std::any_of(p.normalized.begin(), p.normalized.end(),
            [=](double value) { return value < -tolerance; });
        if (!p.usable) continue;
        for (std::size_t j = 0; j < points.size(); ++j) {
            const auto& other = points[j];
            if (!other.usable || i == j) continue;
            bool equal = true, no_worse = true, better = false;
            for (std::size_t k = 0; k < p.f.size(); ++k) {
                equal &= std::abs(other.normalized[k] - p.normalized[k]) <= tolerance;
                no_worse &= other.f[k] <= p.f[k];
                better |= other.f[k] < p.f[k];
            }
            if (equal && j < i && !p.duplicate_of) p.duplicate_of = j;
            p.dominated |= no_worse && better;
        }
    }
}

namespace {
using namespace Ipopt;
void require(bool ok, const char* cause) { if (!ok) throw std::invalid_argument(cause); }
bool positive(double x) { return std::isfinite(x) && x > 0.0; }
class ConstrainedFit final : public TNLP {
public:
    ConstrainedFit(const FitRequest& request, FitResult& result, FitOutcome& outcome, const ObservationFunction& evaluate,
            const std::vector<double>& start, const std::vector<CheckResult>& frozen,
            ParetoScalarization* sweep, double tolerance)
        : request_(request), result_(result), out_(result.minimax.emplace()), outcome_(outcome), evaluate_(evaluate), sweep_(sweep), tolerance_(tolerance), u_(start.size()) {
        std::tie(out_.lower, out_.upper) = request.coordinates.optimizer_bounds();
        out_.point = start;
        if (sweep_) {
            if (std::holds_alternative<AugmentedChebyshev>(sweep_->method)) {
                out_.point.push_back(0.0);
                out_.lower.push_back(-INFINITY);
                out_.upper.push_back(INFINITY);
                require(assemble(out_.point.data(), false), "Chebyshev initial evaluation unavailable");
                out_.point.back() = *std::max_element(out_.values.begin(), out_.values.end());
            }
            return;
        }
        const auto& spec = *request.minimax;
        out_.frozen_checks = frozen;
        require(u_ > 0 && start.size() == request.coordinates.coordinates.size(), "minimax start width");
        require(!spec.targets.empty() && positive(spec.q) && positive(spec.tolerance)
            && positive(spec.activity_distance) && positive(spec.margin), "minimax controls");
        require(frozen.size() == request.checks.size() && spec.group_scales.size() == frozen.size(), "minimax groups/scales");
        ObservationEvaluation initial;
        require(evaluate_(start, true, initial), "minimax initial evaluation unavailable");
        double t = 0.0;
        std::set<std::size_t> targets;
        for (const auto r : spec.targets) {
            require(targets.insert(r).second && r < request.observations.size(), "minimax target index");
            const auto e = check_error(CheckMetric::AbsoluteLog10Ratio, request.observations[r], initial.predictions.at(r)).first;
            require(std::isfinite(e), "minimax nonpositive target");
            t = std::max(t, std::abs(e));
            paired("target", r, request.checks.size(), CheckMetric::AbsoluteLog10Ratio, 0.0, spec.q, u_);
        }
        out_.point.push_back(t + spec.margin * spec.q);
        variable_scales_ = std::vector<double>(u_, 1.0);
        variable_scales_.push_back(spec.q);
        for (std::size_t g = 0; g < frozen.size(); ++g) {
            const auto& group = request.checks[g];
            if (group.report_only) continue;
            require(frozen[g].status != "unavailable" && positive(spec.group_scales[g]), "minimax guard unavailable/scale");
            std::vector<std::size_t> members;
            for (const auto r : group.rows) {
                if (frozen[g].maximum_threshold)
                    paired("maximum", r, g, group.metric, *frozen[g].maximum_threshold, spec.group_scales[g], {});
                if (frozen[g].mean_threshold) {
                    const auto s = out_.point.size();
                    const auto e = check_error(group.metric, request.observations.at(r), initial.predictions.at(r)).first;
                    require(std::isfinite(e), "minimax initial guard error");
                    out_.point.push_back(std::abs(e) + spec.margin * spec.group_scales[g]);
                    variable_scales_.push_back(spec.group_scales[g]);
                    out_.slack_groups.push_back(g);
                    out_.slack_rows.push_back(r);
                    members.push_back(s);
                    paired("link", r, g, group.metric, 0.0, spec.group_scales[g], s);
                }
            }
            if (!members.empty())
                out_.rows.push_back({"mean", 0, g, group.metric, 0.0, *frozen[g].mean_threshold, spec.group_scales[g], {}, members});
        }
        out_.lower.resize(out_.point.size(), 0.0);
        out_.upper.resize(out_.point.size(), INFINITY);
    }
    void paired(const char* kind, std::size_t r, std::size_t g, CheckMetric metric,
                double threshold, double scale, std::optional<std::size_t> auxiliary) {
        for (double sign : {1.0, -1.0})
            out_.rows.push_back({kind, r, g, metric, sign, threshold, scale, auxiliary, {}});
    }
    bool assemble(const Number* x, bool columns) {
        try {
            ObservationEvaluation evaluation;
            if (!evaluate_(std::vector<double>(x, x + u_), columns, evaluation)) {
                core::retain_failure(result_.first_numerical_failure, "observation callback returned false", sweep_ ? "Pareto" : "minimax");
                return false;
            }
            if (sweep_) {
                if (!sweep_->assemble(request_, evaluation, x, columns, out_)) return false;
                evaluation_ = std::move(evaluation);
                return true;
            }
            out_.values.resize(out_.rows.size());
            if (columns) slopes_.resize(out_.rows.size());
            double target_maximum = 0.0;
            if (columns) out_.jacobian.assign(out_.rows.size() * out_.point.size(), 0.0);
            for (std::size_t r = 0; r < out_.rows.size(); ++r) {
                const auto& row = out_.rows[r];
                double value = -row.threshold;
                if (row.members.empty()) {
                    const auto [error, slope] = check_error(row.metric, request_.observations.at(row.row), evaluation.predictions.at(row.row));
                    if (!std::isfinite(error) || !std::isfinite(slope)) return false;
                    value += row.sign * error;
                    if (columns) slopes_[r] = slope;
                    if (row.kind == "target") target_maximum = std::max(target_maximum, std::abs(error));
                    for (std::size_t c = 0; columns && c < u_; ++c)
                        out_.jacobian[r * out_.point.size() + c] = row.sign * slope
                            * evaluation.optimizer_gradient.at(row.row * u_ + c) / row.scale;
                    if (row.auxiliary) {
                        value -= x[*row.auxiliary];
                        if (columns) out_.jacobian[r * out_.point.size() + *row.auxiliary] = -1.0 / row.scale;
                    }
                } else for (const auto s : row.members) {
                    value += x[s] / row.members.size();
                    if (columns) out_.jacobian[r * out_.point.size() + s] = 1.0 / (row.members.size() * row.scale);
                }
                out_.values[r] = value / row.scale;
                if (!std::isfinite(out_.values[r])) return false;
            }
            target_maximum_ = target_maximum;
            evaluation_ = std::move(evaluation);
            return true;
        } catch (const core::ConvergenceFailure& error) { core::retain_failure(result_.first_numerical_failure, error, sweep_ ? "Pareto callback" : "minimax callback"); throw; }
    }
    bool get_nlp_info(Index& n, Index& m, Index& nj, Index& nh, IndexStyleEnum& style) override {
        n = out_.point.size();
        m = sweep_ ? sweep_->groups.size() - std::holds_alternative<EpsilonConstraint>(sweep_->method) : out_.rows.size();
        nj = n * m;
        nh = 0;
        style = C_STYLE;
        return true;
    }
    bool get_bounds_info(Index n, Number* xl, Number* xu, Index m, Number* gl, Number* gu) override {
        for (Index c = 0; c < n; ++c) {
            xl[c] = std::isfinite(out_.lower[c]) ? out_.lower[c] : -1e19;
            xu[c] = std::isfinite(out_.upper[c]) ? out_.upper[c] : 1e19;
        }
        std::fill(gl, gl + m, -1e19);
        std::fill(gu, gu + m, 0.0);
        return true;
    }
    bool get_starting_point(Index, bool ix, Number* x, bool iz, Number*, Number*, Index, bool il, Number*) override {
        if (!ix || iz || il) return false;
        std::copy(out_.point.begin(), out_.point.end(), x);
        return true;
    }
    bool eval_f(Index, const Number* x, bool, Number& f) override {
        if (sweep_) {
            if (!assemble(x, false)) return false;
            f = sweep_->objective;
        } else f = x[u_] / request_.minimax->q;
        return std::isfinite(f);
    }
    bool eval_grad_f(Index n, const Number* x, bool, Number* gradient) override {
        if (sweep_) {
            if (!assemble(x, true)) return false;
            std::copy(sweep_->gradient.begin(), sweep_->gradient.end(), gradient);
            return true;
        }
        std::fill(gradient, gradient + n, 0.0);
        gradient[u_] = 1.0 / request_.minimax->q;
        return true;
    }
    bool eval_g(Index, const Number* x, bool, Index, Number* values) override {
        if (!assemble(x, false)) return false;
        std::copy(out_.values.begin(), out_.values.end(), values);
        return true;
    }
    bool eval_jac_g(Index n, const Number* x, bool, Index m, Index, Index* ir, Index* jc, Number* data) override {
        if (!data) {
            for (Index i = 0; i < m * n; ++i) {
                ir[i] = i / n;
                jc[i] = i % n;
            }
            return true;
        }
        if (!assemble(x, true)) return false;
        std::copy(out_.jacobian.begin(), out_.jacobian.end(), data);
        return true;
    }
    bool eval_h(Index, const Number*, bool, Number, Index, const Number*, bool, Index entries, Index*, Index*, Number*) override {
        return entries == 0;
    }
    bool intermediate_callback(AlgorithmMode mode, Index iteration, Number objective, Number inf_pr, Number inf_du, Number mu, Number step,
                               Number regularization, Number alpha_du, Number alpha_pr, Index trials, const IpoptData*, IpoptCalculatedQuantities*) override {
        core::Scope scope("ipopt_intermediate");
        equilibrium::observe_ipopt(*out_.ipopt_diagnostics, &scope, {int(mode), iteration, trials, objective, inf_pr, inf_du, mu, step, regularization, alpha_du, alpha_pr});
        result_.iterations = iteration;
        if (sweep_) return !request_.expired();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin_).count()
            < request_.controls.maximum_elapsed_time_seconds;
    }
    void finalize_solution(SolverReturn status, Index n, const Number* x, const Number* zl, const Number* zu,
                           Index m, const Number*, const Number* lambda, Number, const IpoptData*, IpoptCalculatedQuantities*) override {
        out_.solver_status = equilibrium::solver_status_name(status);
        out_.point.assign(x, x + n);
        out_.z_lower.assign(zl, zl + n);
        out_.z_upper.assign(zu, zu + n);
        out_.multipliers.assign(lambda, lambda + m);
        finalized_ = true;
    }
    void publish() {
        publish_candidate(result_, std::move(evaluation_), std::vector<double>(out_.point.begin(), out_.point.begin() + u_));
        result_.initial_cost = result_.final_cost = NAN;
        result_.weighted_residuals.clear(); result_.covariance.outcome = FitCovarianceStatus::MinimaxUnavailable;
        outcome_.candidate = FitCandidate::Usable;
    }
    void point_values() {
        require(assemble(out_.point.data(), true), "minimax point unavailable");
        publish();
        outcome_.termination = FitTermination::PointOnly;
        out_.availability = "values_only";
    }
    void finish() {
        if (sweep_ && finalized_) result_.optimizer.assign(out_.point.begin(), out_.point.begin() + u_);
        if (!finalized_ || !assemble(out_.point.data(), true)) { out_.availability = "point_or_columns_unavailable"; return; }
        if (sweep_) result_.physical = std::move(evaluation_.chart.physical);
        for (const auto* operands : {&out_.multipliers, &out_.z_lower, &out_.z_upper, &out_.jacobian})
            require(all_finite(*operands), sweep_ ? "Pareto nonfinite KKT operands" : "minimax nonfinite KKT operands");
        const std::size_t n = out_.point.size();
        std::vector<double> stationarity(n, 0.0);
        if (sweep_) stationarity = sweep_->gradient;
        else stationarity[u_] = 1.0 / request_.minimax->q;
        out_.availability = "available";
        for (std::size_t r = 0; r < out_.values.size(); ++r) {
            const double lambda = out_.multipliers[r];
            out_.primal = std::max(out_.primal, out_.values[r]);
            out_.dual_sign = std::max(out_.dual_sign, -lambda);
            out_.complementarity = std::max(out_.complementarity, std::abs(lambda * out_.values[r]));
            for (std::size_t c = 0; c < n; ++c) stationarity[c] += lambda * out_.jacobian[r * n + c];
        }
        for (std::size_t c = 0; c < n; ++c) {
            const double zl = out_.z_lower[c], zu = out_.z_upper[c];
            const auto bound = [&](double z, double distance, auto& multipliers, auto& distances, auto& active) {
                const double scaled = sweep_ ? distance : distance / variable_scales_[c];
                if (!sweep_) {
                    multipliers.push_back(request_.minimax->q * z);
                    distances.push_back(scaled);
                    if (scaled <= request_.minimax->activity_distance) active.push_back(c);
                }
                if (!std::isfinite(distance)) return;
                out_.primal = std::max(out_.primal, -scaled);
                out_.complementarity = std::max(out_.complementarity, std::abs(z * distance));
            };
            bound(zl, out_.point[c] - out_.lower[c], out_.physical_z_lower, out_.lower_distances, out_.active_lower);
            bound(zu, out_.upper[c] - out_.point[c], out_.physical_z_upper, out_.upper_distances, out_.active_upper);
            out_.dual_sign = std::max({out_.dual_sign, -zl, -zu});
            out_.stationarity = std::max(out_.stationarity, std::abs(stationarity[c] - zl + zu));
        }
        out_.feasible = out_.primal <= tolerance_;
        out_.stationary = std::max({out_.stationarity, out_.dual_sign, out_.complementarity}) <= tolerance_;
        outcome_.termination = out_.solver_status == "SUCCESS" ? FitTermination::IpoptSuccess : FitTermination::IpoptStop;
        if (sweep_) {
            outcome_.candidate = FitCandidate::Usable;
            return;
        }
        const auto physical = evaluation_.chart.physical.size();
        const auto independent = request_.coordinates.active_parameters().size();
        std::vector<double> full(physical, 0.0);
        const auto& spec = *request_.minimax;
        out_.t = out_.point[u_];
        out_.target_maximum = target_maximum_;
        out_.gap = out_.t - out_.target_maximum;
        for (std::size_t r = 0; r < out_.rows.size(); ++r) {
            const auto& row = out_.rows[r];
            const double lambda = out_.multipliers[r], multiplier = spec.q * lambda / row.scale;
            out_.physical_values.push_back(row.scale * out_.values[r]);
            out_.physical_multipliers.push_back(multiplier);
            double root_error = 0.0;
            if (row.members.empty()) {
                const double slope = slopes_[r];
                for (std::size_t p = 0; p < physical; ++p)
                    full[p] += multiplier * row.sign * slope * evaluation_.gradient.at(row.row * physical + p);
                for (std::size_t h = 0; h < evaluation_.chart.holds.size(); ++h) {
                    const auto& hold = evaluation_.chart.holds[h];
                    root_error += std::abs(slope * evaluation_.gradient.at(row.row * physical
                        + independent + h) / row.scale)
                        * hold.uncertainty;
                }
            }
            out_.root_errors.push_back(root_error);
        }
        for (std::size_t h = 0; h < evaluation_.chart.holds.size(); ++h) {
            const auto& hold = evaluation_.chart.holds[h];
            const auto& declaration = request_.holds.at(h);
            const double diameter = evaluation_.chart.physical.at(independent + h);
            const bool regular = std::isfinite(hold.derivative) && hold.derivative != 0.0
                && diameter > declaration.lower && diameter < declaration.upper;
            const double nu = regular ? -full.at(independent + h) / hold.derivative : NAN;
            out_.hold_multipliers.push_back(nu); out_.hold_causes.push_back(regular ? "available" : "singular_or_bracket_boundary");
            for (std::size_t p = 0; p < physical; ++p) full[p] += nu * hold.parameter_derivative.at(p);
        }
        for (std::size_t c = 0; c < u_; ++c) {
            double value = spec.q * (-out_.z_lower[c] + out_.z_upper[c]);
            for (std::size_t p = 0; p < physical; ++p) value += full[p] * evaluation_.chart.map.at(p * u_ + c);
            out_.full_stationarity.push_back(value);
        }
        for (std::size_t h = 0; h < evaluation_.chart.holds.size(); ++h) out_.full_stationarity.push_back(full[independent + h]);
        publish();
    }
    bool finalized_ = false;
    std::chrono::steady_clock::time_point begin_ = std::chrono::steady_clock::now();
private:
    const FitRequest& request_;
    FitResult& result_;
    MinimaxResult& out_;
    FitOutcome& outcome_;  // this estimator's termination, candidate and acceptance; the caller labels them
    const ObservationFunction& evaluate_;
    ParetoScalarization* sweep_;
    double tolerance_;
    std::size_t u_;
    std::vector<double> variable_scales_, slopes_;
    double target_maximum_ = 0.0;
    ObservationEvaluation evaluation_;
};
void run(const FitRequest& request, const std::vector<double>& start, const std::vector<CheckResult>& frozen,
         const ObservationFunction& evaluate, FitResult& result, FitOutcome& outcome, bool point_only = false,
         ParetoScalarization* sweep = nullptr, double tolerance = 0.0) {
    require(sweep || request.minimax.has_value(), "missing minimax declaration");
    if (!sweep) tolerance = request.minimax->tolerance;
    SmartPtr<ConstrainedFit> nlp = new ConstrainedFit(request, result, outcome, evaluate, start, frozen, sweep, tolerance);
    if (point_only) { nlp->point_values(); return; }
    auto& diagnostics = result.minimax->ipopt_diagnostics.emplace();
    const auto [initialized, returned] = equilibrium::run_ipopt(nlp, tolerance,
        request.controls.maximum_iterations, request.controls.maximum_elapsed_time_seconds, false, 1.0, nullptr, 0.0, {},
        &result.minimax->linear_solver);
    diagnostics.initialization_return = initialized; diagnostics.application_return = returned;
    result.minimax->application_status = equilibrium::application_return_name(returned);
    if (initialized != Solve_Succeeded || (returned <= Invalid_Problem_Definition && returned != Invalid_Number_Detected)) {
        result.message = "Ipopt " + equilibrium::application_return_name(initialized) + "; " + result.minimax->application_status;
        result.minimax->availability = "fatal_initialization_or_application";
    } else nlp->finish();
    if (returned != Solve_Succeeded && returned != Solved_To_Acceptable_Level)
        core::retain_failure(result.first_numerical_failure, result.minimax->application_status, sweep ? "Pareto Ipopt" : "minimax Ipopt");
}
template<class Function>
FitResult estimate(const FitRequest& request, Function estimate) {
    FitResult result(request);
    FitOutcome outcome;
    try {
        estimate(result, outcome);
        label(result, outcome);
    } catch (const std::bad_alloc&) { throw; }
    catch (const std::exception& error) {
        retain_density_failure(result.first_numerical_failure, error, request.minimax ? "minimax" : "Pareto");
        result.message = error.what();
    }
    return result;
}
}  // namespace

FitResult solve_minimax(const FitRequest& request, const std::vector<double>& start,
    const std::vector<CheckResult>& frozen, const ObservationFunction& evaluate) {
    return estimate(request, [&](FitResult& result, FitOutcome& outcome) {
        run(request, start, frozen, evaluate, result, outcome);
    });
}
FitResult fit_minimax(const FitRequest& request, const std::optional<std::vector<double>>& evaluation_point) {
    return estimate(request, [&](FitResult& result, FitOutcome& outcome) {
        require(request.minimax.has_value(), "missing minimax declaration");
        validate_fit_request(request, !evaluation_point);
        const auto frozen = evaluate_checks(request, request.baseline.value_or(request.parameters));
        std::vector<std::size_t> selected = request.minimax->targets;
        for (const auto& group : request.checks) if (!group.report_only) selected.insert(selected.end(), group.rows.begin(), group.rows.end());
        ObservationEvaluator evaluator(request, result, selected, true);
        const auto point = fit_start(request);
        const ObservationFunction callback = [&](const auto& u, bool columns, auto& out) { return evaluator.evaluate(u, columns, out); };
        run(request, evaluation_point.value_or(point), frozen, callback, result, outcome, evaluation_point.has_value());
        if (outcome.candidate == FitCandidate::Usable) outcome.acceptance = finish_checks(result, request);
    });
}

ParetoResult pareto(FitRequest request, const ObjectiveGroups& objectives, const ParetoMethod& method,
    double tolerance, int shared_iterations, double shared_seconds) {
    require(!request.minimax, "Pareto sweeps refuse minimax");
    require(request.controls.loss.kind == LossKind::None, "Pareto sweeps refuse robust loss");
    require(request.priors.empty(), "Pareto sweeps refuse priors");
    require(!request.uncertainty, "Pareto sweeps refuse measurement uncertainty");
    for (const auto& row : request.observations)
        require(row.kind != ObservationKind::Stability, "Pareto sweeps refuse stability rows");
    require(positive(tolerance) && shared_iterations > 0 && positive(shared_seconds), "positive Pareto tolerance and shared budgets required");
    const auto count = objectives.size();
    require(count >= 2, "Pareto needs at least two objectives");
    const auto* eps = std::get_if<EpsilonConstraint>(&method);
    const auto* cheb = std::get_if<AugmentedChebyshev>(&method);
    if (eps) {
        require(eps->primary < count, "Pareto primary objective index");
        require(!eps->levels.empty() && std::all_of(eps->levels.begin(), eps->levels.end(),
            [](double e) { return e > 0.0 && e < 1.0; }), "Pareto levels must be in (0, 1)");
    } else {
        require(std::isfinite(cheb->augmentation) && cheb->augmentation >= 0.0, "finite nonnegative Chebyshev augmentation required");
        require(!cheb->weights.empty(), "Chebyshev needs weight vectors");
        for (const auto& row : cheb->weights)
            require(row.size() == count && std::all_of(row.begin(), row.end(), positive), "Chebyshev needs one positive weight per objective");
    }
    validate_fit_request(request);
    const auto n = request.observations.size();
    if (request.weights.empty()) request.weights.assign(n, 1.0);
    std::vector<std::size_t> selected;
    std::vector<bool> used(n);
    for (const auto& group : objectives) {
        require(!group.empty(), "empty Pareto objective");
        for (const auto i : group) {
            require(i < n && request.weights[i] > 0.0, "Pareto objectives need positive-weight observation indices");
            require(!used[i], "overlapping Pareto objectives");
            used[i] = true;
            selected.push_back(i);
        }
    }

    ParetoResult result;
    result.points.resize(eps ? eps->levels.size() : cheb->weights.size());
    result.payoff.resize(count);
    using Clock = std::chrono::steady_clock;
    const auto until = [](Clock::time_point start, double seconds) {
        const auto duration = std::chrono::duration<double>(seconds);
        return duration >= Clock::time_point::max() - start ? Clock::time_point::max()
            : start + std::chrono::duration_cast<Clock::duration>(duration);
    };
    const auto deadline = until(Clock::now(), shared_seconds);
    const auto controls = request.controls;
    const auto fit_deadline = [&] {
        return std::min(deadline, until(Clock::now(), controls.maximum_elapsed_time_seconds));
    };
    for (std::size_t k = 0; k < count; ++k) {
        const auto cutoff = fit_deadline();
        if (Clock::now() >= deadline) {
            result.stop = ParetoStop::Time;
            return result;
        }
        auto anchor = request;
        anchor.required_predictions = used;
        anchor.weights.assign(n, 0.0);
        for (const auto i : objectives[k]) anchor.weights[i] = request.weights[i];
        anchor.evaluation_deadline = cutoff;
        const auto& fitted = result.anchors.emplace_back(fit_from_start(std::move(anchor), nullptr, cutoff));
        if (fitted.usable && std::all_of(selected.begin(), selected.end(), [&](auto i) {
                return fitted.statuses[i] == ObservationStatus::Available && std::isfinite(fitted.residuals[i]);
            }))
            result.payoff[k] = group_costs(request, objectives, fitted.residuals);
        if (!fitted.settled() || result.payoff[k].empty() || !all_finite(result.payoff[k]))
            result.stop = ParetoStop::AnchorFailure;
    }
    if (Clock::now() >= deadline) result.stop = ParetoStop::Time;
    if (result.stop != ParetoStop::None) return result;
    result.nadir_estimate = result.payoff.front();
    for (std::size_t j = 0; j < count; ++j) {
        result.ideal_estimate.push_back(result.payoff[j][j]);
        for (const auto& row : result.payoff) result.nadir_estimate[j] = std::max(result.nadir_estimate[j], row[j]);
        result.scales.push_back(result.nadir_estimate[j] - result.ideal_estimate[j]);
        if (!positive(result.scales[j])) result.no_tradeoff.push_back(j);
    }
    if (!result.no_tradeoff.empty()) {
        result.stop = ParetoStop::NoTradeoff;
        return result;
    }

    auto start = fit_start(request);
    for (std::size_t i = 0; i < result.points.size(); ++i) {
        request.evaluation_deadline = fit_deadline();
        request.controls.maximum_elapsed_time_seconds =
            std::chrono::duration<double>(*request.evaluation_deadline - Clock::now()).count();
        request.controls.maximum_iterations = std::min(controls.maximum_iterations, shared_iterations);
        if (request.controls.maximum_elapsed_time_seconds <= 0.0 || shared_iterations <= 0) {
            result.stop = shared_iterations <= 0 ? ParetoStop::Iterations : ParetoStop::Time;
            break;
        }
        auto& point = result.points[i];
        point.start = start;
        ParetoScalarization scalar{objectives, method, result.ideal_estimate, result.scales, i};
        auto solved = estimate(request, [&](FitResult& trial, FitOutcome& outcome) {
            ObservationEvaluator evaluator(request, trial, selected);
            run(request, start, {}, [&](const auto& v, bool columns, auto& rows) {
                return evaluator.evaluate(v, columns, rows);
            }, trial, outcome, false, &scalar, tolerance);
        });
        point.iterations = solved.iterations;
        shared_iterations -= static_cast<int>(point.iterations);
        point.message = std::move(solved.message);
        point.failures = std::move(solved.failures);
        point.first_numerical_failure = std::move(solved.first_numerical_failure);
        point.optimizer = std::move(solved.optimizer);
        point.physical = std::move(solved.physical);
        if (!point.physical.empty()) {
            point.f = std::move(scalar.f);
            point.normalized = std::move(scalar.normalized);
        }
        point.status = ParetoStatus::Unavailable;
        if (!solved.minimax) continue;
        auto& diagnostics = *solved.minimax;
        if (shared_iterations <= 0 && diagnostics.ipopt_diagnostics
            && diagnostics.ipopt_diagnostics->application_return == Ipopt::Maximum_Iterations_Exceeded)
            result.stop = ParetoStop::Iterations;
        point.solver_status = std::move(diagnostics.solver_status);
        point.application_status = std::move(diagnostics.application_status);
        if (!solved.usable) {
            if (point.message.empty()) point.message = diagnostics.availability;
            continue;
        }
        point.primal = diagnostics.primal;
        point.stationarity = diagnostics.stationarity;
        point.dual_sign = diagnostics.dual_sign;
        point.complementarity = diagnostics.complementarity;
        point.feasible = diagnostics.feasible;
        point.stationary = diagnostics.stationary;
        point.usable = point.feasible && point.stationary;
        point.status = point.usable ? ParetoStatus::Solved : ParetoStatus::Stopped;
        start = point.optimizer;
    }
    if (Clock::now() >= deadline) result.stop = ParetoStop::Time;
    classify_pareto(result.points, tolerance);
    return result;
}
}  // namespace epcsaft::regression
