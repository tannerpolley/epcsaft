#include "regression_checks_shared.hpp"
#include "equilibrium/ipopt.hpp"

namespace regression_checks {
struct AnalyticMinimaxProblem final { FitRequest request; std::vector<CheckResult> frozen; };

HydrationHold analytic_minimax_hold(double upper) {
    HydrationHold hold;
    hold.reference.kind = ObservationKind::SolvationGibbsEnergy;
    hold.reference.temperature = 298.15; hold.reference.pressure = 1.0e5;
    hold.reference.composition = {1.0}; hold.reference.ion_indices = {0, 1};
    hold.reference.stoichiometry = {1, 1}; hold.reference.branch = DensityBranch::Liquid;
    hold.reference.species = {0}; hold.reference.form = ResidualForm::Difference;
    hold.lower = 0.0; hold.upper = upper;
    hold.energy_tolerance = 1.0e-6; hold.diameter_tolerance = 1.0e-10; hold.maximum_iterations = 100;
    return hold;
}

AnalyticMinimaxProblem analytic_minimax_problem(bool b1, double q, double sigma) {
    AnalyticMinimaxProblem problem;
    auto& request = problem.request;
    request.coordinates.coordinates.push_back({{{ParameterFamily::Kij, {1, 2}}}, 0.0, 1.0, 0.0, b1 ? 2.0 : 3.0});
    if (b1) request.coordinates.coordinates.push_back({{{ParameterFamily::SegmentCount, {0}}}, 0.0, 1.0, 0.0, 2.0});
    request.observations.resize(5);
    for (auto& row : request.observations) {
        row.kind = ObservationKind::MeanIonicActivityCoefficient;
        row.form = ResidualForm::LogRatio; row.observed = 1.0; row.scale = 1.0;
    }
    request.weights.assign(5, 1.0);
    request.holds = {analytic_minimax_hold(b1 ? 4.0 : 6.0)};
    request.controls.maximum_iterations = 100; request.controls.maximum_elapsed_time_seconds = 5.0;
    request.minimax = MinimaxRequest{};
    request.minimax->targets = b1 ? std::vector<std::size_t>{0, 1} : std::vector<std::size_t>{0, 1, 2, 3, 4};
    request.minimax->group_scales = b1 ? std::vector<double>{sigma, sigma} : std::vector<double>{};
    request.minimax->q = q; request.minimax->tolerance = 1.0e-10;
    request.minimax->activity_distance = 1.0e-6; request.minimax->margin = 0.1;
    if (b1) {
        CheckGroup maximum; maximum.name = "maximum"; maximum.rows = {2};
        maximum.metric = CheckMetric::AbsoluteLog10Ratio; maximum.maximum = 0.0075;
        request.checks.push_back(maximum);
        CheckResult frozen_maximum; frozen_maximum.name = maximum.name; frozen_maximum.unit = "decade";
        frozen_maximum.status = "pass"; frozen_maximum.rows = maximum.rows;
        frozen_maximum.maximum_threshold = maximum.maximum; problem.frozen.push_back(frozen_maximum);
        CheckGroup mean; mean.name = "mean"; mean.rows = {3, 4};
        mean.metric = CheckMetric::AbsoluteLog10Ratio; mean.mean = 0.0075;
        request.checks.push_back(mean);
        CheckResult frozen_mean; frozen_mean.name = mean.name; frozen_mean.unit = "decade";
        frozen_mean.status = "pass"; frozen_mean.rows = mean.rows;
        frozen_mean.mean_threshold = mean.mean; problem.frozen.push_back(frozen_mean);
    }
    return problem;
}

ObservationFunction analytic_minimax_evaluator(const FitRequest& request) {
    return [&request](const std::vector<double>& u, bool, ObservationEvaluation& out) {
        constexpr double a = 0.01;
        const double ln10 = std::log(10.0);
        const bool b1 = u.size() == 2;
        const std::size_t physical = b1 ? 3 : 2, n = request.observations.size();
        const double x = u[0], z = b1 ? u[1] : 0.0, d = 2.0 * x;
        out = ObservationEvaluation{};
        out.predictions.resize(n); out.residuals.resize(n); out.weighted.resize(n);
        out.statuses.assign(n, ObservationStatus::Available);
        out.gradient.assign(n * physical, 0.0); out.optimizer_gradient.assign(n * u.size(), 0.0);
        out.chart.parameters = request.parameters; out.chart.active = request.coordinates.active_parameters();
        out.chart.active.push_back({ParameterFamily::BornDiameter, {0}});
        out.chart.physical = b1 ? std::vector<double>{x, z, d} : std::vector<double>{x, d};
        out.chart.map = b1 ? std::vector<double>{1.0, 0.0, 0.0, 1.0, 2.0, 0.0}
                           : std::vector<double>{1.0, 2.0};
        HoldResult hold; hold.derivative = 1.0;
        hold.parameter_derivative = b1 ? std::vector<double>{-2.0, 0.0, 1.0} : std::vector<double>{-2.0, 1.0};
        // A bracket-limited hold: its achieved uncertainty is below its last Newton correction.
        hold.correction = 2.0e-3; hold.uncertainty = 1.0e-3;
        hold.iterations = 1; out.chart.holds = {hold};
        for (std::size_t i = 0; i < n; ++i) {
            double e = 0.0; std::vector<double> de(physical, 0.0);
            if (b1 && i == 0) { e = a * (x + z); de = {a, a, 0.0}; }
            else if (b1 && i == 1) { e = a * (3.0 - d / 2.0 - z); de = {0.0, -a, -a / 2.0}; }
            else if (b1 && i == 2) { e = a * x; de = {a, 0.0, 0.0}; }
            else if (b1 && i == 3) { e = a * z; de = {0.0, a, 0.0}; }
            else if (b1) { e = a * (z + 0.5); de = {0.0, a, 0.0}; }
            else if (i < 4) { e = a * x; de = {a, 0.0}; }
            else { e = a * (d / 2.0 - 3.0); de = {0.0, a / 2.0}; }
            const double y = std::pow(10.0, e), weight = request.weights.empty() ? 1.0 : request.weights[i];
            out.predictions[i] = y; out.residuals[i] = std::log(y / request.observations[i].observed);
            out.weighted[i] = std::sqrt(weight) * out.residuals[i]; out.cost += 0.5 * out.weighted[i] * out.weighted[i];
            for (std::size_t p = 0; p < physical; ++p) {
                out.gradient[i * physical + p] = ln10 * y * de[p];
                for (std::size_t c = 0; c < u.size(); ++c)
                    out.optimizer_gradient[i * u.size() + c] += out.gradient[i * physical + p] * out.chart.map[p * u.size() + c];
            }
        }
        return true;
    };
}

void check_minimax_kkt(const std::string& id, const MinimaxResult& m, const std::string& inputs) {
    agree(id + "/primal", "scaled_primal_norm", "1", m.primal, 0.0, 1.0e-8, 0.0,
        inputs);
    agree(id + "/stationarity", "scaled_stationarity_norm", "1", m.stationarity, 0.0, 1.0e-8, 0.0,
        inputs);
    agree(id + "/dual_sign", "scaled_dual_sign_norm", "1", m.dual_sign, 0.0, 1.0e-8, 0.0,
        inputs);
    agree(id + "/complementarity", "scaled_complementarity_norm", "1", m.complementarity, 0.0,
        1.0e-8, 0.0, inputs);
}

void check_b1_minimax(const std::string& id, const FitRequest& request, const FitResult& result,
                      const std::vector<double>& start) {
    const auto inputs = fields({field("q", request.minimax->q), field("sigma", request.minimax->group_scales[0]),
        field("start_x", start[0]), field("start_z", start[1]), field("a_per_decade", 0.01)});
    CHECK(result.minimax.has_value());
    const auto& m = *result.minimax;
    truth(id + "/available",
  result.usable && m.availability == "available" && m.feasible && m.stationary, inputs);
    const std::vector<double> coordinates = {0.75, 0.5, 1.5}, errors = {0.0125, 0.0175, 0.0075, 0.005, 0.010};
    for (std::size_t i = 0; i < coordinates.size(); ++i)
        agree(id + "/coordinate/" + std::to_string(i), "physical_coordinate", "1", result.chart.physical[i],
      coordinates[i], 1.0e-7, 0.0, inputs);
    agree(id + "/H", "H", "1", result.chart.physical[2] - 2.0 * result.chart.physical[0], 0.0,
  1.0e-12, 0.0, inputs);
    for (std::size_t i = 0; i < errors.size(); ++i)
        agree(id + "/error/" + std::to_string(i), "log10_prediction_ratio", "decade",
      check_error(CheckMetric::AbsoluteLog10Ratio, request.observations[i], result.predictions[i]).first,
      errors[i], 1.0e-9, 0.0, inputs);
    agree(id + "/t", "minimax_t", "decade", m.t, 0.0175, 1.0e-9, 0.0,
  inputs);
    agree(id + "/target_maximum", "target_maximum", "decade", m.target_maximum, 0.0175, 1.0e-9, 0.0,
  inputs);
    agree(id + "/gap", "epigraph_gap", "decade", m.gap, 0.0, 1.0e-9, 0.0,
  inputs);
    CHECK(m.rows.size() == m.physical_values.size() && m.rows.size() == m.physical_multipliers.size());
    double mu_e2 = 0.0, mu_max = 0.0, mu_e4 = 0.0, mu_e5 = 0.0;
    for (std::size_t i = 0; i < m.rows.size(); ++i) {
        const auto& r = m.rows[i]; double value = 0.0, multiplier = 0.0;
        if (r.kind == "target") {
            value = r.sign * errors[r.row] - m.t;
            if (r.row == 1 && r.sign == 1.0) { multiplier = 1.0; mu_e2 = m.physical_multipliers[i]; }
        } else if (r.kind == "maximum") {
            value = r.sign * errors[r.row] - 0.0075;
            if (r.group == 0 && r.sign == 1.0) { multiplier = 1.0; mu_max = m.physical_multipliers[i]; }
        } else if (r.kind == "link") {
            const double slack = errors[r.row]; value = r.sign * errors[r.row] - slack;
            if (r.sign == 1.0) {
                multiplier = 0.5;
                if (r.row == 3) mu_e4 = m.physical_multipliers[i]; else mu_e5 = m.physical_multipliers[i];
                CHECK(r.auxiliary.has_value());
                agree(id + "/slack/" + std::to_string(r.row), "mean_slack", "decade",
              m.point.at(*r.auxiliary), slack, 1.0e-9, 0.0, inputs);
            }
        } else { value = 0.0; multiplier = 1.0; }
        agree(id + "/row/" + std::to_string(i), "physical_constraint", "decade", m.physical_values[i],
      value, 1.0e-9, 0.0, inputs);
        agree(id + "/multiplier/" + std::to_string(i), "physical_row_multiplier", "1", m.physical_multipliers[i],
      multiplier, 1.0e-6, 0.0, inputs);
        // Only e2 depends on d (de2/dd = -a/2): its scaled root error is (a/2)/scale times the hold uncertainty.
        agree(id + "/root_error/" + std::to_string(i), "scaled_root_error", "1", m.root_errors.at(i),
      r.members.empty() && r.row == 1 ? 0.005 / r.scale * 1.0e-3 : 0.0, 0.0, 1.0e-12, inputs);
    }
    for (const double z : m.physical_z_lower)
        agree(id + "/lower_multiplier", "physical_bound_multiplier", "1", z, 0.0, 1.0e-6, 0.0,
      inputs);
    for (const double z : m.physical_z_upper)
        agree(id + "/upper_multiplier", "physical_bound_multiplier", "1", z, 0.0, 1.0e-6, 0.0,
      inputs);
    agree(id + "/nu", "equality_hold_multiplier", "decade_per_H", m.hold_multipliers.at(0), 0.005,
  1.0e-6, 0.0, inputs);
    CHECK(m.full_stationarity.size() == 3);
    for (std::size_t i = 0; i < m.full_stationarity.size(); ++i)
        agree(id + "/full_stationarity/" + std::to_string(i), "full_space_stationarity", "decade_per_coordinate",
      m.full_stationarity[i], 0.0, 1.0e-8, 0.0, inputs);
    agree(id + "/stationarity_x", "stationarity_x", "decade_per_x", 0.01 * mu_max - 2.0 * m.hold_multipliers[0],
  0.0, 1.0e-8, 0.0, inputs);
    agree(id + "/stationarity_z", "stationarity_z", "decade_per_z", -0.01 * mu_e2 + 0.01 * (mu_e4 + mu_e5),
  0.0, 1.0e-8, 0.0, inputs);
    agree(id + "/stationarity_d", "stationarity_d", "decade_per_d", -0.01 * mu_e2 / 2.0 + m.hold_multipliers[0],
  0.0, 1.0e-8, 0.0, inputs);
    CHECK(result.chart.map == std::vector<double>({1.0, 0.0, 0.0, 1.0, 2.0, 0.0}));
    CHECK(result.chart.holds[0].parameter_derivative == std::vector<double>({-2.0, 0.0, 1.0}));
    agree(id + "/H_d", "H_d", "1", result.chart.holds[0].derivative, 1.0, 0.0, 0.0,
  inputs);
    agree(id + "/hold_residual", "H", "1", result.chart.holds[0].energy_error, 0.0, 1.0e-12, 0.0,
  inputs);
    check_minimax_kkt(id, m, inputs);
}

void check_d7_minimax() {
    for (bool typed : {false, true}) {
        const auto p = analytic_minimax_problem(false, 0.02, 0.02);
        const auto real = analytic_minimax_evaluator(p.request);
        int calls = 0;
        core::Convergence record; record.stop = core::Stop::left_domain; record.residual = 0.25;
        record.criterion = {std::shared_ptr<const policy::Tolerance>{}, &policy::DENSITY_ROOT_RESIDUAL}; record.cause = "R2-D7 observation action refused";
        const ObservationFunction refused = [&](const auto& x, bool columns, auto& out) {
            if (calls++ == 0) return real(x, columns, out);
            if (typed) throw core::ConvergenceFailure(record);
            return false;
        };
        const auto result = solve_minimax(p.request, {0.5}, p.frozen, refused);
        CHECK(result.first_numerical_failure && result.minimax && result.minimax->ipopt_diagnostics);
        CHECK(result.minimax->ipopt_diagnostics->initialization_return == int(Ipopt::Solve_Succeeded));
        CHECK(result.minimax->ipopt_diagnostics->application_return.has_value());
        if (typed) {
            CHECK(result.first_numerical_failure->stop == record.stop && result.first_numerical_failure->residual == record.residual);
            CHECK(result.first_numerical_failure->criterion == record.criterion && result.first_numerical_failure->cause == record.cause);
        } else CHECK(result.first_numerical_failure->cause.find("observation callback returned false") != std::string::npos);
    }
    std::optional<equilibrium::IpoptDiagnostics> observed(std::in_place);
    for (int mode : {0, 1, 0}) equilibrium::observe_ipopt(*observed, nullptr, {mode, 7, 3, 1, 2, 3, 4, 5, 6, 7, 8});
    CHECK(observed->callbacks == 3 && observed->restoration_entries == 1 && observed->first_restoration_iteration == 7);
    CHECK(observed->last->mode == 0 && observed->last->alpha_pr == 8 && observed->last->line_search_trials == 3);
    for (const auto& start : std::vector<std::vector<double>>{{0.25, 0.25}, {1.0, 1.0}}) {
        const auto problem = analytic_minimax_problem(true, 0.02, 0.02);
        const auto evaluate = analytic_minimax_evaluator(problem.request);
        const auto result = solve_minimax(problem.request, start, problem.frozen, evaluate);
        check_b1_minimax("r2-d7-b1/start-" + number(start[0]), problem.request, result, start);
    }
    {
        const std::vector<double> start = {0.25, 0.25};
        const auto problem = analytic_minimax_problem(true, 0.01, 0.04);
        const auto evaluate = analytic_minimax_evaluator(problem.request);
        const auto result = solve_minimax(problem.request, start, problem.frozen, evaluate);
        check_b1_minimax("r2-d7-b1/rescaled", problem.request, result, start);
    }
    const auto problem = analytic_minimax_problem(false, 0.02, 0.02);
    const auto evaluate = analytic_minimax_evaluator(problem.request);
    for (const double x : {0.5, 2.5}) {
        const std::vector<double> start = {x};
        const auto result = solve_minimax(problem.request, start, problem.frozen, evaluate);
        const std::string id = "r2-d7-b2/start-" + number(x);
        const auto inputs = fields({field("q", problem.request.minimax->q), field("start_x", x), field("a_per_decade", 0.01)});
        CHECK(result.minimax.has_value());
        const auto& m = *result.minimax;
        truth(id + "/available",
            result.usable && m.availability == "available" && m.feasible && m.stationary, inputs);
        agree(id + "/x", "x", "1", result.chart.physical[0], 1.5, 1.0e-7, 0.0,
            inputs);
        agree(id + "/d", "d", "1", result.chart.physical[1], 3.0, 1.0e-7, 0.0,
            inputs);
        agree(id + "/H", "H", "1", result.chart.physical[1] - 2.0 * result.chart.physical[0], 0.0,
            1.0e-12, 0.0, inputs);
        agree(id + "/t", "minimax_t", "decade", m.t, 0.015, 1.0e-9, 0.0,
            inputs);
        agree(id + "/target_maximum", "target_maximum", "decade", m.target_maximum, 0.015, 1.0e-9, 0.0,
            inputs);
        agree(id + "/gap", "epigraph_gap", "decade", m.gap, 0.0, 1.0e-9, 0.0,
            inputs);
        CHECK(m.rows.size() == m.physical_values.size());
        for (std::size_t i = 0; i < m.rows.size(); ++i) {
            const auto& row = m.rows[i];
            const double e = check_error(row.metric, problem.request.observations[row.row], result.predictions[row.row]).first;
            agree(id + "/row/" + std::to_string(i), "physical_constraint", "decade", m.physical_values[i],
                row.sign * e - m.t, 1.0e-9, 0.0, inputs);
        }
        check_minimax_kkt(id, m, inputs);
    }
}

}  // namespace regression_checks

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.regression.r2-d7-minimax-analytic", "R2-D7"}, regression_checks::check_d7_minimax, "R2"},
    });
}
