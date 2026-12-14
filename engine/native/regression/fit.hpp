#pragma once

#include <chrono>
#include <cstdint>

#include "regression/coordinates.hpp"
#include "regression/observations.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace epcsaft::regression {

enum class LossKind { None, Huber, SoftLOne, Cauchy, Arctan };
struct FitLoss final {
    LossKind kind = LossKind::None;
    double scale = 0.0;  // required for a robust loss
};
struct GaussianPrior final {
    std::vector<std::size_t> coordinates;
    std::vector<double> mean, covariance;  // base-value units, covariance is row-major
    std::vector<std::vector<double>> contrasts{};
};

// Ceres trust-region controls; omitted tolerances select their named policies. The
// iteration and time budgets are caller inputs with no default (ALG-FIT): a fit refuses its
// request until the caller sets both.
struct FitControls final {
    policy::SolverOptions solver_options;
    int maximum_iterations = 0;
    double maximum_elapsed_time_seconds = 0.0;
    int workers = 0;  // native threads evaluating state groups or candidates, this one included; 0: one per hardware thread
    FitLoss loss{};
};

struct CheckGroup final {
    std::string name;
    std::vector<std::size_t> rows;
    CheckMetric metric = CheckMetric::AbsoluteDifference;
    std::optional<double> maximum, mean;
    bool baseline = false, report_only = false;
};
struct CheckResult final {
    std::string name, unit, status;
    std::vector<std::size_t> rows, failed_rows;
    std::vector<double> errors, slopes;
    double maximum = 0.0, mean = 0.0;
    std::size_t argmax = 0;
    std::optional<double> maximum_threshold, mean_threshold, baseline_maximum, baseline_mean;
    bool report_only = false;
};
// Guarded minimax: physical epigraph/slacks; positive row scales and exact first actions.
struct MinimaxRequest final {
    std::vector<std::size_t> targets;
    std::vector<double> group_scales;
    double q = 0.0, tolerance = 0.0, activity_distance = 0.0, margin = 0.0;
};
struct MinimaxRow final {
    std::string kind;
    std::size_t row = 0, group = 0;
    CheckMetric metric = CheckMetric::AbsoluteDifference;
    double sign = 0.0, threshold = 0.0, scale = 0.0;
    std::optional<std::size_t> auxiliary;
    std::vector<std::size_t> members;
};
struct MinimaxResult final {
    std::string availability = "not_evaluated", application_status, solver_status, linear_solver;
    bool feasible = false, stationary = false;
    double t = 0.0, target_maximum = 0.0, gap = 0.0;
    double primal = 0.0, stationarity = 0.0, dual_sign = 0.0, complementarity = 0.0;
    std::vector<double> point, lower, upper, values, physical_values, jacobian;
    std::vector<double> multipliers, physical_multipliers, z_lower, z_upper, physical_z_lower, physical_z_upper;
    std::vector<double> lower_distances, upper_distances, hold_multipliers, full_stationarity, root_errors;
    std::vector<std::size_t> slack_groups, slack_rows, active_lower, active_upper;
    std::vector<std::string> hold_causes;
    std::vector<MinimaxRow> rows;
    std::vector<CheckResult> frozen_checks;
    std::optional<equilibrium::IpoptDiagnostics> ipopt_diagnostics;
};
enum class MeasuredInputKind { Temperature, Pressure, MoleFraction, Molality };
struct MeasuredInput final {
    MeasuredInputKind kind = MeasuredInputKind::Temperature;
    std::size_t species = 0;  // MoleFraction only
    double sigma = 0.0, lower = 0.0, upper = 0.0;
    std::string unit;
};
struct MeasurementGroup final {
    std::vector<std::size_t> rows;
    std::vector<MeasuredInput> inputs;
    std::vector<std::size_t> dependent_species;
    double feed_total_mol = 0.0;  // required for an equilibrium feed chart
};
struct MeasurementUncertainty final {
    std::vector<MeasurementGroup> groups;
    std::vector<double> output_sigma;
    // At most one, row-major m x m: positive-weight outputs in row order, then active inputs in column order.
    std::optional<std::vector<double>> covariance, correlation;
};
// Under a declared matrix, penalties are squared whitened input components, input_cost is conditional on the
// outputs and jacobian is whitened; corrections stay standardized physical corrections.
struct InputReconciliation final {
    std::vector<double> values, corrections, penalties, jacobian;
    std::vector<std::size_t> row_groups, column_groups, column_inputs;
    double output_cost = 0.0, input_cost = 0.0;
};
struct FitRequest final {
    Parameters parameters;
    std::optional<ThermochemistryRecord> thermochemistry;
    CoordinateSet coordinates;
    std::vector<Observation> observations;
    // Relative weights w_i >= 0 (empty: all one). The optimizer residual is sqrt(w_i) r_i with
    // r_i in the declared form; an absolute uncertainty enters only through a Difference scale.
    std::vector<double> weights;
    FitControls controls;
    std::vector<HydrationHold> holds;
    std::vector<CheckGroup> checks{};
    std::optional<Parameters> baseline{};
    bool singular_vectors = false;
    std::optional<MinimaxRequest> minimax{};
    std::optional<MeasurementUncertainty> uncertainty{};
    // Engine-internal start: dense columns, shifts and optional measured-input columns (see fit_from_start).
    std::optional<std::vector<double>> start{};
    std::vector<std::size_t> groups{};  // declared labels, one per observation
    std::vector<GaussianPrior> priors{};
    std::vector<std::size_t> multiplicities{};  // internal robust bootstrap replication, one count per observation
    CalibrationLaws calibration_laws{};
    // A zero-weight row required by a caller still needs its prediction failure reported.
    std::vector<bool> required_predictions{};
    // Absolute cutoff for starting observations, including unweighted final checks.
    std::optional<std::chrono::steady_clock::time_point> evaluation_deadline{};
    bool expired() const {
        return evaluation_deadline && std::chrono::steady_clock::now() >= *evaluation_deadline;
    }
};

// One rejected trial: the observation that failed, its typed cause and the optimizer point. A
// trial the model or an owner refuses by exception (InadmissibleTrial) carries the observation
// count as its index and the verbatim message, so an internal error stays visible as its cause.
struct TrialFailure final {
    std::size_t trial = 0;
    std::size_t observation = 0;
    std::vector<double> optimizer;
    ObservationStatus status = ObservationStatus::Nonfinite;
    std::string message;
    bool jacobian = false;
    std::vector<ResidualEnergyAction> parameter_actions{};
    std::optional<core::Convergence> first_numerical_failure;
    std::optional<double> central_value{};
    std::optional<core::Convergence> convergence{};
    std::vector<VirialParameterColumn> virial_columns{};
};

// NotEvaluated until a usable candidate's covariance is examined. Available needs a settled interior point of
// full rank without stability rows; every other value is the cause it is not.
enum class FitCovarianceStatus {
    NotEvaluated, Available, NotConverged, RankDeficient, StabilityPenalty, ActiveBound, Unavailable, MinimaxUnavailable, MissingVarianceFactor,
    SingularInformation, IndefiniteInformation
};
inline const char* covariance_status(FitCovarianceStatus outcome) noexcept {
    return std::array{"not_evaluated", "available", "not_converged", "rank_deficient", "stability_penalty",
        "active_bound", "unavailable", "minimax_unavailable", "missing_variance_factor",
        "singular_information", "indefinite_information"}[std::size_t(outcome)];
}
template<class Record>
const char* covariance_status(const Record& record) noexcept {
    return covariance_status(record.outcome);
}

// Linearized inverse information and its map to physical rows. The Jacobian rank
// and the signed curvature of the objective have separate diagnostics.
struct FitCovariance final {
    FitCovarianceStatus outcome = FitCovarianceStatus::NotEvaluated;
    std::string assumption;
    std::size_t rank = 0;
    std::size_t data_rank = 0;
    std::vector<double> singular_values, right_vectors, left_vectors;
    std::vector<double> information_singular_values;  // singular values of the positive-curvature rows
    std::optional<double> information_margin;  // 1 - ||K||^2 on the retained subspace, when tested
    double projected_gradient_norm = 0.0;
    std::vector<std::size_t> objective_rows;  // left-vector row labels: observations, inputs, then priors
    std::vector<std::size_t> active_bounds;  // optimizer coordinates at a bound
    std::vector<double> optimizer;  // U x U, symmetric
    std::vector<double> base;  // covariance before the sparse or dense physical target map
    // Reuse the published joint Jacobian for on-demand conditional information.
    std::vector<std::size_t> data_rows;
    std::vector<double> column_scales, prior_jacobian;
    std::vector<double> physical;   // R x R, symmetric
    std::optional<double> variance_factor;  // sum(w r^2) / (n_w - rank) over the n_w rows with w > 0
    std::vector<double> sandwich_optimizer, sandwich_physical;
    std::vector<std::optional<double>> sandwich_se_ratio;
    std::vector<std::vector<double>> prior_variance_ratio, prior_contrast_variance_ratio;  // per prior block
};

struct StabilityTransition final {
    std::size_t observation = 0;
    std::vector<double> previous_optimizer, optimizer;
    std::optional<equilibrium::StabilityTrial> previous_trial, trial;
    std::string previous_classification, classification, kind;
};
EPC_API StabilityTransition stability_transition(std::size_t, const std::vector<double>&, const Prediction&,
    const std::vector<double>&, const Prediction&);

// A fit's outcome is three named values. fit() owns them for least squares and Minimax for minimax;
// label() is the one place that writes their strings into FitResult, word for word.
// Termination. NotRun: the request was refused before any optimizer ran, or minimax produced no point.
// StartRejected: the start's evaluation was rejected. Failure: a round-start gradient failed or Ceres reported
// FAILURE. CallbackFailure: Ceres USER_FAILURE. AllHeld: every coordinate is held at an active bound. Settled:
// Ceres convergence with unchanged held membership. IterationLimit, TimeLimit: the fit's budgets. CeresLimit:
// Ceres NO_CONVERGENCE. IpoptSuccess, IpoptStop: Ipopt's solver status. PointOnly: a minimax point evaluation.
enum class FitTermination {
    NotRun, StartRejected, Failure, CallbackFailure, AllHeld, Settled, IterationLimit, TimeLimit, CeresLimit,
    IpoptSuccess, IpoptStop, PointOnly
};
// The returned point only. Absent: no committed evaluation of it is published; predictions, residuals and
// weighted_residuals are empty and final_cost keeps its default zero. Values: its committed evaluation is
// published but is not usable. Usable: published and usable. A published minimax candidate keeps NaN costs and
// empty weighted_residuals.
enum class FitCandidate { Absent, Values, Usable };
enum class FitAcceptance { NotEvaluated, Pass, Fail, Unavailable };
struct FitOutcome final {
    FitTermination termination = FitTermination::NotRun;
    FitCandidate candidate = FitCandidate::Absent;
    FitAcceptance acceptance = FitAcceptance::NotEvaluated;
};

struct PredictionUncertainty final {
    FitCovarianceStatus outcome = FitCovarianceStatus::NotEvaluated;
    std::string message{};
    std::optional<double> value{}, variance{};
    ObservationStatus observation_status = ObservationStatus::NotEvaluated;
    std::optional<double> sandwich_variance{};
};

struct FitResult final {
    FitResult() = default;
    explicit FitResult(const FitRequest& request) : solver_options(request.controls.solver_options.resolved({})) {}
    policy::SolverOptions solver_options;
    // Ceres: converged | limit_reached | initial_evaluation_failed | failed | invalid_setup;
    // minimax: converged | limit_or_failure | point_evaluated | invalid_setup.
    FitTermination termination_kind = FitTermination::NotRun;
    bool settled() const {
        return termination_kind == FitTermination::Settled || termination_kind == FitTermination::AllHeld;
    }
    std::string status = "invalid_setup";
    std::string termination = "not_run";
    std::string message;
    bool usable = false;  // a finite candidate point with values was published; status says how it terminated
    double data_cost = 0.0, stability_cost = 0.0, prior_cost = 0.0;
    std::string target_kind;
    std::vector<double> optimizer;
    std::vector<double> physical;  // one value per physical row of the coordinate set
    Parameters parameters;
    std::vector<std::optional<Prediction>> saturation_predictions, stability_predictions;
    std::vector<StabilityTransition> stability_transitions;
    std::vector<double> predictions;
    std::vector<double> residuals;           // declared form, unweighted
    std::vector<double> weighted_residuals;  // sqrt(w) r, the optimizer residual; whitened under a declared matrix
    std::vector<double> robust_weights;      // rho' per observation, zero for rows excluded from the objective
    std::vector<double> objective_gradient;  // all optimizer columns, including measured inputs
    std::vector<double> physical_jacobian;   // n x R: d(value)/d(theta)
    std::vector<double> optimizer_jacobian;  // n x U: Ceres weighted residual columns; minimax raw value columns
    std::vector<ObservationStatus> statuses;  // NotEvaluated for skipped rows or rows after a failed prediction
    std::vector<TrialFailure> failures;
    std::size_t iterations = 0;
    std::size_t residual_evaluations = 0;
    std::size_t jacobian_evaluations = 0;
    std::size_t trial_failures = 0;
    std::vector<double> iteration_seconds, iteration_costs;  // per Ceres iteration, 0 = the start
    // Ceres: complete objective; minimax: unavailable (NaN). A failed Ceres evaluation leaves zero, never a partial
    // or infinite sum. final_cost and the row vectors are evaluated if and only if a candidate was published
    // (predictions non-empty). initial_cost is evaluated once the start was committed and survives a later
    // final-point failure, where final_cost keeps its default zero.
    double initial_cost = 0.0;
    double final_cost = 0.0;
    FitCovariance covariance;
    bool refit_negative_curvature = false;  // witness from the exact Hessian of an affine robust refit
    std::vector<PredictionUncertainty> prediction_uncertainty;
    std::vector<core::NumericalRank> rank_records;
    std::optional<core::Convergence> first_numerical_failure;
    EvaluatedCoordinates chart;
    std::vector<CheckResult> checks;
    std::string acceptance = "not_evaluated";
    std::optional<MinimaxResult> minimax;
    std::optional<InputReconciliation> reconciliation;
};

enum class InformationStatus { EmptyData, NoFreeInterest, RankDeficient, FullRank };
struct ProjectedInformation final {
    InformationStatus outcome = InformationStatus::EmptyData;
    const char* status() const {
        switch (outcome) {
            case InformationStatus::EmptyData: return "empty_data";
            case InformationStatus::NoFreeInterest: return "no_free_interest";
            case InformationStatus::RankDeficient: return "rank_deficient";
            case InformationStatus::FullRank: return "full_rank";
        }
        return "unknown";
    }
    std::vector<std::size_t> interest, nuisance;
    std::vector<double> scales, singular_values, right_vectors, information; // row major, V columns
    std::size_t nuisance_rank = 0, rank = 0;
    double rank_floor = 0;
};

struct ConditionalInformation final {
    ProjectedInformation data, tangent;
    std::optional<ProjectedInformation> augmented, augmented_tangent;
};

// Whitened optimizer columns, with optional separate prior rows. Interest scales
// are in base units. The FitResult overload includes reconciled inputs as nuisance.
EPC_API ConditionalInformation project_information(const std::vector<double>& jacobian,
    const std::vector<double>& column_scales, const std::vector<std::size_t>& interest,
    const std::vector<std::size_t>& nuisance, const std::vector<double>& scales,
    const std::vector<std::size_t>& active_bounds, const std::vector<double>& prior_jacobian);
EPC_API ConditionalInformation conditional_information(const FitResult& result,
    const std::vector<std::size_t>& interest, std::vector<std::size_t> nuisance, const std::vector<double>& scales);

struct ObservationEvaluation final {
    policy::SolverOptions solver_options;
    std::vector<std::optional<Prediction>> saturation_predictions, stability_predictions;
    std::vector<double> predictions, residuals, gradient, weighted, optimizer_gradient;
    // Public point columns: optimizer_gradient is dy/dv; this field is dr/dv at unit weight (with uncertainty, the
    // complete standardized and, under a declared matrix, whitened objective columns).
    std::vector<double> residual_optimizer_gradient;
    std::vector<ObservationStatus> statuses;
    double cost = 0.0, data_cost = 0.0, stability_cost = 0.0, prior_cost = 0.0;
    std::vector<double> robust_weights, loss_curvature;
    std::optional<core::Convergence> first_numerical_failure;
    std::size_t first_numerical_failure_observation = 0;
    EvaluatedCoordinates chart;
    std::optional<InputReconciliation> reconciliation;
    std::vector<double> input_gradient;
    std::vector<std::vector<double>> state_densities, reference_values;
};
class ObservationEvaluator final {
public:
    struct Impl;
    EPC_API ObservationEvaluator(const FitRequest& request, FitResult& failures, const std::vector<std::size_t>& rows);
    EPC_API bool evaluate(const std::vector<double>& optimizer, bool columns, ObservationEvaluation& out);
private:
    friend FitResult fit_minimax(const FitRequest&, const std::optional<std::vector<double>>&);
    ObservationEvaluator(const FitRequest&, FitResult&, const std::vector<std::size_t>&, bool admitted);
    std::shared_ptr<Impl> impl_;
};
// Point clients share the fit's objective, optimizer chart and accepted state.
struct FitPoint final {
    double cost = 0.0, data_cost = 0.0, prior_cost = 0.0;
    std::vector<double> gradient;
    std::optional<TrialFailure> failure;
    bool outside_bounds = false;
};

class FitPointEvaluator final {
public:
    explicit FitPointEvaluator(FitRequest request, bool design = false,
        const std::vector<Observation>* coordinate_sources = nullptr);
    FitPointEvaluator(FitRequest request, std::chrono::steady_clock::time_point screen_deadline);
    ~FitPointEvaluator();
    FitPointEvaluator(const FitPointEvaluator&) = delete;
    FitPointEvaluator& operator=(const FitPointEvaluator&) = delete;

    FitPoint evaluate(const std::vector<double>& point, bool gradient);
    std::vector<double> declared_start() const;
    const auto& bounds() const { return bounds_; }
    std::string target_kind() const;
    std::vector<double> scales() const;
    std::pair<std::size_t, std::vector<double>> information_rows() const;
    bool independent_measurement(std::size_t row) const;
    FitPoint design_row(Observation row, double weight, const std::vector<double>& point) const;

private:
    FitPointEvaluator(FitRequest request, bool design, const std::vector<Observation>* coordinate_sources,
        std::optional<std::chrono::steady_clock::time_point> screen_deadline);
    FitResult diagnostics_;
    std::unique_ptr<ObservationEvaluator::Impl> evaluator_;
    std::pair<std::vector<double>, std::vector<double>> bounds_;
};

std::size_t fit_jacobian_rank(const double* singular_values, std::size_t count);

EPC_API std::vector<CheckResult> evaluate_checks(const FitRequest& request, const Parameters& stored);
std::vector<CheckResult> evaluate_checks(const FitRequest& request, const Parameters& stored, FitResult* final,
    const std::vector<Observation>* reconciled = nullptr);
EPC_API std::vector<Observation> observations_at(const FitRequest& request, const std::vector<double>& optimizer,
    const std::vector<double>& errors);  // signed native differences or decades, for manufactured recovery
std::chrono::steady_clock::time_point fit_deadline_after(double seconds);

// Private to native candidate drivers. Returns the admitted prefix after all helpers join.
enum class FitBatch { Screen, Evolution, Polish, Profile, Anchor };
std::size_t run_fit_candidates(FitBatch batch, std::size_t count, int requested,
    std::chrono::steady_clock::time_point deadline, const std::function<void(std::size_t)>& body);
// Native overlap checks observe the actual inner evaluator, before any row partitioning.
using CandidateProbe = void (*)(FitBatch, std::size_t, int);
extern thread_local CandidateProbe candidate_probe;

// The calling host may install a cancellation poll on its own thread.
using FitInterruptPoll = bool (*)();
EPC_API FitInterruptPoll set_fit_interrupt_poll(FitInterruptPoll poll);
struct EPC_EXCEPTION FitInterrupted final {};
void check_fit_interrupt();
EPC_API FitResult fit(const FitRequest& request, const std::vector<Observation>& prediction_rows = {});
EPC_API FitResult fit_from_start(FitRequest request, const std::vector<double>& start);
// A null start uses the request's declared start without rebasing its physical values.
FitResult fit_from_start(FitRequest request, const std::vector<double>* start,
    std::optional<std::chrono::steady_clock::time_point> deadline);
EPC_API std::vector<FitResult> fit_sequence(FitRequest request, const std::vector<std::vector<double>>& starts,
    int iterations, double seconds, const std::vector<Observation>& prediction_rows = {});  // shared budgets, ordered results; unstarted points are absent

// Shared unweighted check algebra and final publication, used by both native estimators.
void publish_candidate(FitResult& result, ObservationEvaluation evaluation, const std::vector<double>& point);
FitAcceptance finish_checks(FitResult& result, const FitRequest& request, const std::vector<Observation>* reconciled = nullptr);
void label(FitResult& result, const FitOutcome& outcome);
EPC_API void reduce_stability_acceptance(FitOutcome& outcome, const Prediction& prediction);
using ObservationFunction = std::function<bool(const std::vector<double>&, bool, ObservationEvaluation&)>;
FitResult solve_minimax(const FitRequest& request, const std::vector<double>& start,
    const std::vector<CheckResult>& frozen, const ObservationFunction& evaluate);
EPC_API FitResult fit_minimax(const FitRequest& request, const std::optional<std::vector<double>>& point = {});
void validate_fit_request(const FitRequest& request, bool optimizing = true);
// The initial optimizer point: CoordinateSet::start, with the enthalpy-shift entries taken from request.start.
std::vector<double> fit_start(const FitRequest& request);

}  // namespace epcsaft::regression
