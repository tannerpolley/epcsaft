#include "regression/fit.hpp"
#include "equilibrium/ipopt.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>
#include <new>
#include <stdexcept>

namespace epcsaft::regression {
namespace {
using namespace Ipopt;
void require(bool ok, const char* cause) { if (!ok) throw std::invalid_argument(cause); }
bool positive(double x) { return std::isfinite(x) && x > 0.0; }
class Minimax final : public TNLP {
public:
    Minimax(const FitRequest& request, FitResult& result, FitOutcome& outcome, const ObservationFunction& evaluate,
            const std::vector<double>& start, const std::vector<CheckResult>& frozen)
        : request_(request), result_(result), out_(result.minimax.emplace()), outcome_(outcome), evaluate_(evaluate), spec_(*request.minimax), u_(start.size()) {
        out_.frozen_checks = frozen;
        require(u_ > 0 && start.size() == request.coordinates.coordinates.size(), "minimax start width");
        require(!spec_.targets.empty() && positive(spec_.q) && positive(spec_.tolerance)
            && positive(spec_.activity_distance) && positive(spec_.margin), "minimax controls");
        require(frozen.size() == request.checks.size() && spec_.group_scales.size() == frozen.size(), "minimax groups/scales");
        std::tie(out_.lower, out_.upper) = request.coordinates.optimizer_bounds();
        out_.point = start;
        ObservationEvaluation initial;
        require(evaluate_(start, true, initial), "minimax initial evaluation unavailable");
        double t = 0.0;
        std::set<std::size_t> targets;
        for (const auto r : spec_.targets) {
            require(targets.insert(r).second && r < request.observations.size(), "minimax target index");
            const auto e = check_error(CheckMetric::AbsoluteLog10Ratio, request.observations[r], initial.predictions.at(r)).first;
            require(std::isfinite(e), "minimax nonpositive target");
            t = std::max(t, std::abs(e));
            paired("target", r, request.checks.size(), CheckMetric::AbsoluteLog10Ratio, 0.0, spec_.q, u_);
        }
        out_.point.push_back(t + spec_.margin * spec_.q);
        variable_scales_ = std::vector<double>(u_, 1.0);
        variable_scales_.push_back(spec_.q);
        for (std::size_t g = 0; g < frozen.size(); ++g) {
            const auto& group = request.checks[g];
            if (group.report_only) continue;
            require(frozen[g].status != "unavailable" && positive(spec_.group_scales[g]), "minimax guard unavailable/scale");
            std::vector<std::size_t> members;
            for (const auto r : group.rows) {
                if (frozen[g].maximum_threshold)
                    paired("maximum", r, g, group.metric, *frozen[g].maximum_threshold, spec_.group_scales[g], {});
                if (frozen[g].mean_threshold) {
                    const auto s = out_.point.size();
                    const auto e = check_error(group.metric, request.observations.at(r), initial.predictions.at(r)).first;
                    require(std::isfinite(e), "minimax initial guard error");
                    out_.point.push_back(std::abs(e) + spec_.margin * spec_.group_scales[g]);
                    variable_scales_.push_back(spec_.group_scales[g]);
                    out_.slack_groups.push_back(g);
                    out_.slack_rows.push_back(r);
                    members.push_back(s);
                    paired("link", r, g, group.metric, 0.0, spec_.group_scales[g], s);
                }
            }
            if (!members.empty())
                out_.rows.push_back({"mean", 0, g, group.metric, 0.0, *frozen[g].mean_threshold, spec_.group_scales[g], {}, members});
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
                core::retain_failure(result_.first_numerical_failure, "observation callback returned false", "minimax");
                return false;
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
        } catch (const core::ConvergenceFailure& error) { core::retain_failure(result_.first_numerical_failure, error, "minimax callback"); throw; }
    }
    bool get_nlp_info(Index& n, Index& m, Index& nj, Index& nh, IndexStyleEnum& style) override {
        n = out_.point.size();
        m = out_.rows.size();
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
    bool eval_f(Index, const Number* x, bool, Number& f) override { f = x[u_] / spec_.q; return std::isfinite(f); }
    bool eval_grad_f(Index n, const Number*, bool, Number* gradient) override {
        std::fill(gradient, gradient + n, 0.0);
        gradient[u_] = 1.0 / spec_.q;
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
        if (!finalized_ || !assemble(out_.point.data(), true)) { out_.availability = "point_or_columns_unavailable"; return; }
        for (const auto* operands : {&out_.multipliers, &out_.z_lower, &out_.z_upper, &out_.jacobian})
            require(all_finite(*operands), "minimax nonfinite KKT operands");
        const std::size_t n = out_.point.size(), physical = evaluation_.chart.physical.size();
        const auto independent = request_.coordinates.active_parameters().size();
        std::vector<double> stationarity(n, 0.0), full(physical, 0.0);
        stationarity[u_] = 1.0 / spec_.q;
        out_.t = out_.point[u_];
        out_.availability = "available";
        out_.target_maximum = target_maximum_;
        out_.gap = out_.t - out_.target_maximum;
        for (std::size_t r = 0; r < out_.rows.size(); ++r) {
            const auto& row = out_.rows[r];
            const double lambda = out_.multipliers[r], multiplier = spec_.q * lambda / row.scale;
            out_.physical_values.push_back(row.scale * out_.values[r]);
            out_.physical_multipliers.push_back(multiplier);
            out_.primal = std::max(out_.primal, out_.values[r]); out_.dual_sign = std::max(out_.dual_sign, -lambda);
            out_.complementarity = std::max(out_.complementarity, std::abs(lambda * out_.values[r]));
            for (std::size_t c = 0; c < n; ++c) stationarity[c] += lambda * out_.jacobian[r * n + c];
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
        for (std::size_t c = 0; c < n; ++c) {
            const double zl = out_.z_lower[c], zu = out_.z_upper[c];
            const auto bound = [&](double z, double distance, auto& multipliers, auto& distances, auto& active) {
                multipliers.push_back(spec_.q * z);
                const double scaled = distance / variable_scales_[c];
                distances.push_back(scaled);
                if (!std::isfinite(distance)) return;
                out_.primal = std::max(out_.primal, -scaled);
                out_.complementarity = std::max(out_.complementarity, std::abs(z * distance));
                if (scaled <= spec_.activity_distance) active.push_back(c);
            };
            bound(zl, out_.point[c] - out_.lower[c], out_.physical_z_lower, out_.lower_distances, out_.active_lower);
            bound(zu, out_.upper[c] - out_.point[c], out_.physical_z_upper, out_.upper_distances, out_.active_upper);
            out_.dual_sign = std::max({out_.dual_sign, -zl, -zu});
            out_.stationarity = std::max(out_.stationarity, std::abs(stationarity[c] - zl + zu));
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
            double value = spec_.q * (-out_.z_lower[c] + out_.z_upper[c]);
            for (std::size_t p = 0; p < physical; ++p) value += full[p] * evaluation_.chart.map.at(p * u_ + c);
            out_.full_stationarity.push_back(value);
        }
        for (std::size_t h = 0; h < evaluation_.chart.holds.size(); ++h) out_.full_stationarity.push_back(full[independent + h]);
        out_.feasible = out_.primal <= spec_.tolerance;
        out_.stationary = std::max({out_.stationarity, out_.dual_sign, out_.complementarity}) <= spec_.tolerance;
        publish();
        outcome_.termination = out_.solver_status == "SUCCESS" ? FitTermination::IpoptSuccess : FitTermination::IpoptStop;
    }
    bool finalized_ = false;
    std::chrono::steady_clock::time_point begin_ = std::chrono::steady_clock::now();
private:
    const FitRequest& request_;
    FitResult& result_;
    MinimaxResult& out_;
    FitOutcome& outcome_;  // this estimator's termination, candidate and acceptance; the caller labels them
    const ObservationFunction& evaluate_;
    const MinimaxRequest& spec_;
    std::size_t u_;
    std::vector<double> variable_scales_, slopes_;
    double target_maximum_ = 0.0;
    ObservationEvaluation evaluation_;
};
void run(const FitRequest& request, const std::vector<double>& start, const std::vector<CheckResult>& frozen,
         const ObservationFunction& evaluate, FitResult& result, FitOutcome& outcome, bool point_only = false) {
    require(request.minimax.has_value(), "missing minimax declaration");
    SmartPtr<Minimax> nlp = new Minimax(request, result, outcome, evaluate, start, frozen);
    if (point_only) { nlp->point_values(); return; }
    auto& diagnostics = result.minimax->ipopt_diagnostics.emplace();
    const auto [initialized, returned] = equilibrium::run_ipopt(nlp, request.minimax->tolerance,
        request.controls.maximum_iterations, request.controls.maximum_elapsed_time_seconds, false, 1.0, nullptr, 0.0, {},
        &result.minimax->linear_solver);
    diagnostics.initialization_return = initialized; diagnostics.application_return = returned;
    result.minimax->application_status = equilibrium::application_return_name(returned);
    if (initialized != Solve_Succeeded || (returned <= Invalid_Problem_Definition && returned != Invalid_Number_Detected)) {
        result.message = "Ipopt " + equilibrium::application_return_name(initialized) + "; " + result.minimax->application_status;
        result.minimax->availability = "fatal_initialization_or_application";
    } else nlp->finish();
    if (returned != Solve_Succeeded && returned != Solved_To_Acceptable_Level)
        core::retain_failure(result.first_numerical_failure, result.minimax->application_status, "minimax Ipopt");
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
        retain_density_failure(result.first_numerical_failure, error, "minimax");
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
}  // namespace epcsaft::regression
