//! Fit declarations and published diagnostics. A trial value, a usable
//! estimate and an independently accepted estimate are distinct outcomes.
use crate::coordinates::{CalibrationLaws, CoordinateSet, ParameterValues};
use crate::loss::Loss;
use std::{fmt::Debug, time::Instant};

/// Payloads owned by the observation, measurement, property and solver layers.
/// The unit binding supports chart-only declarations before those layers are linked.
pub trait FitTypes {
    type SolverOptions: Debug + Clone + Default;
    type Thermochemistry: Debug + Clone;
    type Observation: Debug + Clone;
    type Hold: Debug + Clone;
    type Uncertainty: Debug + Clone;
    type Reconciliation: Debug + Clone;
    type ParameterAction: Debug + Clone;
    type Convergence: Debug + Clone;
    type VirialColumn: Debug + Clone;
    type Prediction: Debug + Clone;
    type StabilityTrial: Debug + Clone;
    type Rank: Debug + Clone;
    type Chart: Debug + Clone + Default;
}
impl FitTypes for () {
    type SolverOptions = ();
    type Thermochemistry = ();
    type Observation = ();
    type Hold = ();
    type Uncertainty = ();
    type Reconciliation = ();
    type ParameterAction = ();
    type Convergence = ();
    type VirialColumn = ();
    type Prediction = ();
    type StabilityTrial = ();
    type Rank = ();
    type Chart = ();
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LossKind {
    #[default]
    None,
    Huber,
    SoftLOne,
    Cauchy,
    Arctan,
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FitLoss {
    pub kind: LossKind,
    /// Required for robust losses.
    pub scale: f64,
}
impl From<FitLoss> for Loss {
    fn from(loss: FitLoss) -> Self {
        match loss.kind {
            LossKind::None => Loss::None,
            LossKind::Huber => Loss::Huber(loss.scale),
            LossKind::SoftLOne => Loss::SoftLOne(loss.scale),
            LossKind::Cauchy => Loss::Cauchy(loss.scale),
            LossKind::Arctan => Loss::Arctan(loss.scale),
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct GaussianPrior {
    pub coordinates: Vec<usize>,
    /// In base-value units, with row-major covariance.
    pub mean: Vec<f64>,
    pub covariance: Vec<f64>,
    pub contrasts: Vec<Vec<f64>>,
}
/// Both budgets must be supplied before optimizing.
#[derive(Clone, Debug, Default)]
pub struct FitControls<S = ()> {
    pub solver_options: S,
    pub maximum_iterations: i32,
    pub maximum_elapsed_time_seconds: f64,
    /// Native threads including the caller. Zero selects one per hardware thread.
    pub workers: i32,
    pub loss: FitLoss,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CheckMetric {
    #[default]
    AbsoluteDifference,
    AbsoluteLog10Ratio,
}
impl From<CheckMetric> for crate::minimax::Metric {
    fn from(value: CheckMetric) -> Self {
        match value {
            CheckMetric::AbsoluteDifference => Self::Difference,
            CheckMetric::AbsoluteLog10Ratio => Self::Decades,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct CheckGroup {
    pub name: String,
    pub rows: Vec<usize>,
    pub metric: CheckMetric,
    pub maximum: Option<f64>,
    pub mean: Option<f64>,
    pub baseline: bool,
    pub report_only: bool,
}
#[derive(Clone, Debug, Default)]
pub struct CheckResult {
    pub name: String,
    pub unit: String,
    pub status: String,
    pub rows: Vec<usize>,
    pub failed_rows: Vec<usize>,
    pub errors: Vec<f64>,
    pub slopes: Vec<f64>,
    pub maximum: f64,
    pub mean: f64,
    pub argmax: usize,
    pub maximum_threshold: Option<f64>,
    pub mean_threshold: Option<f64>,
    pub baseline_maximum: Option<f64>,
    pub baseline_mean: Option<f64>,
    pub report_only: bool,
}

/// Physical epigraph and slacks, with positive row scales.
#[derive(Clone, Debug, Default)]
pub struct MinimaxRequest {
    pub targets: Vec<usize>,
    pub group_scales: Vec<f64>,
    pub q: f64,
    pub tolerance: f64,
    pub activity_distance: f64,
    pub margin: f64,
}
#[derive(Clone, Debug, Default)]
pub struct MinimaxRow {
    pub kind: String,
    pub row: usize,
    pub group: usize,
    pub metric: CheckMetric,
    pub sign: f64,
    pub threshold: f64,
    pub scale: f64,
    pub auxiliary: Option<usize>,
    pub members: Vec<usize>,
}

#[derive(Clone, Debug)]
pub struct MinimaxResult {
    pub availability: String,
    pub application_status: String,
    pub solver_status: String,
    pub linear_solver: String,
    pub feasible: bool,
    pub stationary: bool,
    pub t: f64,
    pub target_maximum: f64,
    pub gap: f64,
    pub primal: f64,
    pub stationarity: f64,
    pub dual_sign: f64,
    pub complementarity: f64,
    pub point: Vec<f64>,
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
    pub values: Vec<f64>,
    pub physical_values: Vec<f64>,
    pub jacobian: Vec<f64>,
    pub multipliers: Vec<f64>,
    pub physical_multipliers: Vec<f64>,
    pub z_lower: Vec<f64>,
    pub z_upper: Vec<f64>,
    pub physical_z_lower: Vec<f64>,
    pub physical_z_upper: Vec<f64>,
    pub lower_distances: Vec<f64>,
    pub upper_distances: Vec<f64>,
    pub hold_multipliers: Vec<f64>,
    pub full_stationarity: Vec<f64>,
    pub root_errors: Vec<f64>,
    pub slack_groups: Vec<usize>,
    pub slack_rows: Vec<usize>,
    pub active_lower: Vec<usize>,
    pub active_upper: Vec<usize>,
    pub hold_causes: Vec<String>,
    pub rows: Vec<MinimaxRow>,
    pub frozen_checks: Vec<CheckResult>,
    pub ipopt_diagnostics: Option<epcsaft_eq::nlp::Evidence>,
}
impl Default for MinimaxResult {
    fn default() -> Self {
        Self {
            availability: "not_evaluated".into(),
            application_status: Default::default(),
            solver_status: Default::default(),
            linear_solver: Default::default(),
            feasible: Default::default(),
            stationary: Default::default(),
            t: Default::default(),
            target_maximum: Default::default(),
            gap: Default::default(),
            primal: Default::default(),
            stationarity: Default::default(),
            dual_sign: Default::default(),
            complementarity: Default::default(),
            point: Default::default(),
            lower: Default::default(),
            upper: Default::default(),
            values: Default::default(),
            physical_values: Default::default(),
            jacobian: Default::default(),
            multipliers: Default::default(),
            physical_multipliers: Default::default(),
            z_lower: Default::default(),
            z_upper: Default::default(),
            physical_z_lower: Default::default(),
            physical_z_upper: Default::default(),
            lower_distances: Default::default(),
            upper_distances: Default::default(),
            hold_multipliers: Default::default(),
            full_stationarity: Default::default(),
            root_errors: Default::default(),
            slack_groups: Default::default(),
            slack_rows: Default::default(),
            active_lower: Default::default(),
            active_upper: Default::default(),
            hold_causes: Default::default(),
            rows: Default::default(),
            frozen_checks: Default::default(),
            ipopt_diagnostics: Default::default(),
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct FitRequest<T: FitTypes = ()> {
    pub parameters: ParameterValues,
    pub thermochemistry: Option<T::Thermochemistry>,
    pub coordinates: CoordinateSet,
    pub observations: Vec<T::Observation>,
    /// Relative weights w >= 0 (empty means all one). Residuals are sqrt(w) r.
    /// Absolute uncertainty enters through the declared difference scale.
    pub weights: Vec<f64>,
    pub controls: FitControls<T::SolverOptions>,
    pub holds: Vec<T::Hold>,
    pub checks: Vec<CheckGroup>,
    pub baseline: Option<ParameterValues>,
    pub singular_vectors: bool,
    pub minimax: Option<MinimaxRequest>,
    pub uncertainty: Option<T::Uncertainty>,
    /// Internal start for dense columns, shifts and optional measured inputs.
    pub start: Option<Vec<f64>>,
    /// One group label per observation.
    pub groups: Vec<usize>,
    pub priors: Vec<GaussianPrior>,
    /// Internal robust bootstrap replication count per observation.
    pub multiplicities: Vec<usize>,
    pub calibration_laws: CalibrationLaws,
    /// Require prediction diagnostics even for zero-weight rows.
    pub required_predictions: Vec<bool>,
    /// Absolute cutoff for starting observations, including final checks.
    pub evaluation_deadline: Option<Instant>,
}
impl<T: FitTypes> FitRequest<T> {
    pub fn expired(&self) -> bool {
        self.evaluation_deadline
            .is_some_and(|deadline| Instant::now() >= deadline)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ObservationStatus {
    #[default]
    NotEvaluated,
    Available,
    ReferenceUnavailable,
    DensityUnavailable,
    CentralSolveUnavailable,
    TopologyEvent,
    MissingMolarMass,
    ThermochemistryUnavailable,
    NonpositiveLogArgument,
    ActionUnavailable,
    Nonfinite,
    InadmissibleTrial,
    PinnedSpecies,
}
impl ObservationStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "not_evaluated",
            Self::Available => "available",
            Self::ReferenceUnavailable => "reference_unavailable",
            Self::DensityUnavailable => "density_unavailable",
            Self::CentralSolveUnavailable => "central_solve_unavailable",
            Self::TopologyEvent => "topology_event",
            Self::MissingMolarMass => "missing_molar_mass",
            Self::ThermochemistryUnavailable => "thermochemistry_unavailable",
            Self::NonpositiveLogArgument => "nonpositive_log_argument",
            Self::ActionUnavailable => "action_unavailable",
            Self::Nonfinite => "nonfinite",
            Self::InadmissibleTrial => "inadmissible_trial",
            Self::PinnedSpecies => "held_species",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FitCovarianceStatus {
    #[default]
    NotEvaluated,
    Available,
    NotConverged,
    RankDeficient,
    StabilityPenalty,
    ActiveBound,
    Unavailable,
    MinimaxUnavailable,
    MissingVarianceFactor,
    SingularInformation,
    IndefiniteInformation,
}
impl FitCovarianceStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "not_evaluated",
            Self::Available => "available",
            Self::NotConverged => "not_converged",
            Self::RankDeficient => "rank_deficient",
            Self::StabilityPenalty => "stability_penalty",
            Self::ActiveBound => "active_bound",
            Self::Unavailable => "unavailable",
            Self::MinimaxUnavailable => "minimax_unavailable",
            Self::MissingVarianceFactor => "missing_variance_factor",
            Self::SingularInformation => "singular_information",
            Self::IndefiniteInformation => "indefinite_information",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FitAcceptance {
    #[default]
    NotEvaluated,
    Pass,
    Fail,
    Unavailable,
}
impl FitAcceptance {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "not_evaluated",
            Self::Pass => "pass",
            Self::Fail => "fail",
            Self::Unavailable => "unavailable",
        }
    }
}

/// A rejected trial. Owner refusals carry the observation count as their index
/// and retain the original message and numerical evidence.
#[derive(Clone, Debug)]
pub struct TrialFailure<T: FitTypes = ()> {
    pub trial: usize,
    pub observation: usize,
    pub optimizer: Vec<f64>,
    pub status: ObservationStatus,
    pub message: String,
    pub jacobian: bool,
    pub parameter_actions: Vec<T::ParameterAction>,
    pub first_numerical_failure: Option<T::Convergence>,
    pub central_value: Option<f64>,
    pub convergence: Option<T::Convergence>,
    pub virial_columns: Vec<T::VirialColumn>,
}
impl<T: FitTypes> Default for TrialFailure<T> {
    fn default() -> Self {
        Self {
            trial: Default::default(),
            observation: Default::default(),
            optimizer: Default::default(),
            status: ObservationStatus::Nonfinite,
            message: Default::default(),
            jacobian: Default::default(),
            parameter_actions: Default::default(),
            first_numerical_failure: Default::default(),
            central_value: Default::default(),
            convergence: Default::default(),
            virial_columns: Default::default(),
        }
    }
}

/// Jacobian rank and signed objective curvature are independent diagnostics.
#[derive(Clone, Debug, Default)]
pub struct FitCovariance {
    pub outcome: FitCovarianceStatus,
    pub assumption: String,
    pub rank: usize,
    pub data_rank: usize,
    pub singular_values: Vec<f64>,
    pub right_vectors: Vec<f64>,
    pub left_vectors: Vec<f64>,
    /// Singular values of positive-curvature rows.
    pub information_singular_values: Vec<f64>,
    /// 1 - ||K||² on the retained subspace when tested.
    pub information_margin: Option<f64>,
    pub projected_gradient_norm: f64,
    /// Left-vector labels in observation, input, prior order.
    pub objective_rows: Vec<usize>,
    pub active_bounds: Vec<usize>,
    /// Symmetric U x U.
    pub optimizer: Vec<f64>,
    /// Base covariance before the physical target map.
    pub base: Vec<f64>,
    pub data_rows: Vec<usize>,
    pub column_scales: Vec<f64>,
    pub prior_jacobian: Vec<f64>,
    /// Symmetric R x R.
    pub physical: Vec<f64>,
    /// sum(w r²) / (n_w - rank) over rows with w > 0.
    pub variance_factor: Option<f64>,
    pub sandwich_optimizer: Vec<f64>,
    pub sandwich_physical: Vec<f64>,
    pub sandwich_se_ratio: Vec<Option<f64>>,
    /// Ratios per prior block.
    pub prior_variance_ratio: Vec<Vec<f64>>,
    pub prior_contrast_variance_ratio: Vec<Vec<f64>>,
}
#[derive(Clone, Debug, Default)]
pub struct StabilityTransition<S = ()> {
    pub observation: usize,
    pub previous_optimizer: Vec<f64>,
    pub optimizer: Vec<f64>,
    pub previous_trial: Option<S>,
    pub trial: Option<S>,
    pub previous_classification: String,
    pub classification: String,
    pub kind: String,
}

#[derive(Clone, Debug, Default)]
pub struct PredictionUncertainty {
    pub outcome: FitCovarianceStatus,
    pub message: String,
    pub value: Option<f64>,
    pub variance: Option<f64>,
    pub observation_status: ObservationStatus,
    pub sandwich_variance: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FitTermination {
    #[default]
    NotRun,
    StartRejected,
    Failure,
    CallbackFailure,
    AllPinned,
    Settled,
    IterationLimit,
    TimeLimit,
    CeresLimit,
    IpoptSuccess,
    IpoptStop,
    PointOnly,
}
impl FitTermination {
    /// Published status for a returned candidate. An absent final point can
    /// override this status when the complete outcome is labeled.
    pub fn label(self) -> &'static str {
        use FitTermination::*;
        match self {
            NotRun => "invalid_setup",
            StartRejected => "initial_evaluation_failed",
            Failure | CallbackFailure => "failed",
            AllPinned | Settled | IpoptSuccess => "converged",
            IterationLimit | TimeLimit | CeresLimit => "limit_reached",
            IpoptStop => "limit_or_failure",
            PointOnly => "point_evaluated",
        }
    }
}
/// Absent has no committed evaluation. Values publishes an unusable point.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FitCandidate {
    #[default]
    Absent,
    Values,
    Usable,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FitOutcome {
    pub termination: FitTermination,
    pub candidate: FitCandidate,
    pub acceptance: FitAcceptance,
}

#[derive(Clone, Debug)]
pub struct FitResult<T: FitTypes = ()> {
    pub solver_options: T::SolverOptions,
    pub termination_kind: FitTermination,
    pub status: String,
    pub termination: String,
    pub message: String,
    pub usable: bool,
    pub data_cost: f64,
    pub stability_cost: f64,
    pub prior_cost: f64,
    pub target_kind: String,
    pub optimizer: Vec<f64>,
    /// One value per physical row of the chart.
    pub physical: Vec<f64>,
    pub parameters: ParameterValues,
    pub saturation_predictions: Vec<Option<T::Prediction>>,
    pub stability_predictions: Vec<Option<T::Prediction>>,
    pub stability_transitions: Vec<StabilityTransition<T::StabilityTrial>>,
    pub predictions: Vec<f64>,
    /// Declared form, unweighted.
    pub residuals: Vec<f64>,
    /// sqrt(w) r, whitened under a declared matrix. Empty for minimax.
    pub weighted_residuals: Vec<f64>,
    /// rho' per observation, zero for rows excluded from the objective.
    pub robust_weights: Vec<f64>,
    /// All optimizer columns, including measured inputs.
    pub objective_gradient: Vec<f64>,
    /// n x R, d(value)/d(theta).
    pub physical_jacobian: Vec<f64>,
    /// n x U, weighted residual columns for least squares, raw values for minimax.
    pub optimizer_jacobian: Vec<f64>,
    /// Skipped and unreached rows remain NotEvaluated.
    pub statuses: Vec<ObservationStatus>,
    pub failures: Vec<TrialFailure<T>>,
    pub iterations: usize,
    pub residual_evaluations: usize,
    pub jacobian_evaluations: usize,
    pub trial_failures: usize,
    /// Per iteration, index zero is the start.
    pub iteration_seconds: Vec<f64>,
    pub iteration_costs: Vec<f64>,
    /// Complete objective only. A committed start survives a failed final
    /// evaluation, whose cost stays zero. Published minimax costs are NaN.
    pub initial_cost: f64,
    pub final_cost: f64,
    pub covariance: FitCovariance,
    /// Exact Hessian witness for an affine robust refit.
    pub refit_negative_curvature: bool,
    pub prediction_uncertainty: Vec<PredictionUncertainty>,
    pub rank_records: Vec<T::Rank>,
    pub first_numerical_failure: Option<T::Convergence>,
    pub chart: T::Chart,
    pub checks: Vec<CheckResult>,
    pub acceptance: String,
    pub minimax: Option<MinimaxResult>,
    pub reconciliation: Option<T::Reconciliation>,
}
impl<T: FitTypes> Default for FitResult<T> {
    fn default() -> Self {
        Self {
            solver_options: Default::default(),
            termination_kind: Default::default(),
            status: "invalid_setup".into(),
            termination: "not_run".into(),
            message: Default::default(),
            usable: Default::default(),
            data_cost: Default::default(),
            stability_cost: Default::default(),
            prior_cost: Default::default(),
            target_kind: Default::default(),
            optimizer: Default::default(),
            physical: Default::default(),
            parameters: Default::default(),
            saturation_predictions: Default::default(),
            stability_predictions: Default::default(),
            stability_transitions: Default::default(),
            predictions: Default::default(),
            residuals: Default::default(),
            weighted_residuals: Default::default(),
            robust_weights: Default::default(),
            objective_gradient: Default::default(),
            physical_jacobian: Default::default(),
            optimizer_jacobian: Default::default(),
            statuses: Default::default(),
            failures: Default::default(),
            iterations: Default::default(),
            residual_evaluations: Default::default(),
            jacobian_evaluations: Default::default(),
            trial_failures: Default::default(),
            iteration_seconds: Default::default(),
            iteration_costs: Default::default(),
            initial_cost: Default::default(),
            final_cost: Default::default(),
            covariance: Default::default(),
            refit_negative_curvature: Default::default(),
            prediction_uncertainty: Default::default(),
            rank_records: Default::default(),
            first_numerical_failure: Default::default(),
            chart: Default::default(),
            checks: Default::default(),
            acceptance: "not_evaluated".into(),
            minimax: Default::default(),
            reconciliation: Default::default(),
        }
    }
}

impl<T: FitTypes> FitResult<T> {
    pub fn settled(&self) -> bool {
        matches!(
            self.termination_kind,
            FitTermination::Settled | FitTermination::AllPinned
        )
    }

    /// Publish both status and solver termination, retaining the minimax
    /// solver's verbatim termination string.
    pub fn label(&mut self, outcome: FitOutcome) -> crate::Result<()> {
        use FitTermination::*;
        let t = outcome.termination;
        let absent = outcome.candidate == FitCandidate::Absent;
        let ceres = !matches!(
            t,
            NotRun | StartRejected | IpoptSuccess | IpoptStop | PointOnly
        );
        self.termination = match t {
            NotRun | StartRejected | PointOnly => "not_run",
            IpoptSuccess | IpoptStop => {
                &self
                    .minimax
                    .as_ref()
                    .ok_or(crate::Error::InvalidInput)?
                    .solver_status
            }
            AllPinned | Settled => "convergence",
            Failure => "failure",
            CallbackFailure => "user_failure",
            IterationLimit | TimeLimit | CeresLimit => "no_convergence",
        }
        .into();
        self.termination_kind = t;
        self.status = if absent && (ceres || t == IpoptSuccess) {
            "failed"
        } else {
            t.label()
        }
        .into();
        match t {
            AllPinned => self.message = "every coordinate is pinned at an active bound".into(),
            IterationLimit => self.message = "iteration limit reached".into(),
            TimeLimit => self.message = "time limit reached".into(),
            IpoptSuccess | IpoptStop => {
                self.message =
                    "local constrained estimate; global feasibility and optimality unresolved"
                        .into()
            }
            _ => {}
        }
        if ceres && absent {
            self.message
                .insert_str(0, "the final point could not be evaluated: ")
        }
        self.usable = outcome.candidate == FitCandidate::Usable;
        self.acceptance = outcome.acceptance.as_str().into();
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FitInterrupted;
impl From<FitInterrupted> for crate::workers::FitError {
    fn from(_: FitInterrupted) -> Self {
        Self::Interrupted
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_preserve_unset_budgets_and_absent_evidence() {
        let mut request: FitRequest = FitRequest::default();
        assert_eq!(
            (
                request.controls.maximum_iterations,
                request.controls.maximum_elapsed_time_seconds,
                request.controls.workers
            ),
            (0, 0., 0)
        );
        assert_eq!(
            request.controls.loss,
            FitLoss {
                kind: LossKind::None,
                scale: 0.
            }
        );
        assert!(
            request.start.is_none()
                && request.minimax.is_none()
                && request.uncertainty.is_none()
                && request.baseline.is_none()
        );
        assert!(
            request.weights.is_empty()
                && request.required_predictions.is_empty()
                && !request.expired()
        );
        request.evaluation_deadline = Some(Instant::now());
        assert!(request.expired());
        let group = CheckGroup::default();
        assert_eq!(group.metric, CheckMetric::AbsoluteDifference);
        assert!(
            !group.baseline
                && !group.report_only
                && group.maximum.is_none()
                && group.mean.is_none()
        );
        assert_eq!(MinimaxResult::default().availability, "not_evaluated");
        assert!(MinimaxRow::default().auxiliary.is_none());
        let result: FitResult = FitResult::default();
        assert_eq!(
            (&*result.status, &*result.termination, &*result.acceptance),
            ("invalid_setup", "not_run", "not_evaluated")
        );
        assert!(
            !result.usable
                && !result.settled()
                && result.predictions.is_empty()
                && result.residuals.is_empty()
                && result.weighted_residuals.is_empty()
        );
        assert_eq!((result.initial_cost, result.final_cost), (0., 0.));
        assert!(
            result.first_numerical_failure.is_none()
                && result.covariance.variance_factor.is_none()
                && result.covariance.information_margin.is_none()
        );
        let uncertainty = PredictionUncertainty::default();
        assert_eq!(uncertainty.outcome, FitCovarianceStatus::NotEvaluated);
        assert_eq!(
            uncertainty.observation_status,
            ObservationStatus::NotEvaluated
        );
        assert!(
            uncertainty.value.is_none()
                && uncertainty.variance.is_none()
                && uncertainty.sandwich_variance.is_none()
        );
        let failure: TrialFailure = TrialFailure::default();
        assert_eq!(failure.status, ObservationStatus::Nonfinite);
        assert!(failure.central_value.is_none() && failure.convergence.is_none());
        assert_eq!(
            FitOutcome::default(),
            FitOutcome {
                termination: FitTermination::NotRun,
                candidate: FitCandidate::Absent,
                acceptance: FitAcceptance::NotEvaluated
            }
        );
    }

    #[test]
    fn loss_and_metric_conversion_preserve_the_declared_scale_and_form() {
        for (kind, loss) in [
            (LossKind::None, Loss::None),
            (LossKind::Huber, Loss::Huber(2.)),
            (LossKind::SoftLOne, Loss::SoftLOne(2.)),
            (LossKind::Cauchy, Loss::Cauchy(2.)),
            (LossKind::Arctan, Loss::Arctan(2.)),
        ] {
            assert_eq!(Loss::from(FitLoss { kind, scale: 2. }), loss);
        }
        use crate::minimax::Metric;
        assert!(matches!(
            Metric::from(CheckMetric::AbsoluteDifference),
            Metric::Difference
        ));
        assert!(matches!(
            Metric::from(CheckMetric::AbsoluteLog10Ratio),
            Metric::Decades
        ));
        assert_eq!(
            crate::workers::FitError::from(FitInterrupted),
            crate::workers::FitError::Interrupted
        );
    }

    #[test]
    fn native_status_vocabulary() {
        {
            use ObservationStatus::*;
            assert_eq!(
                [
                    NotEvaluated,
                    Available,
                    ReferenceUnavailable,
                    DensityUnavailable,
                    CentralSolveUnavailable,
                    TopologyEvent,
                    MissingMolarMass,
                    ThermochemistryUnavailable,
                    NonpositiveLogArgument,
                    ActionUnavailable,
                    Nonfinite,
                    InadmissibleTrial,
                    PinnedSpecies
                ]
                .map(ObservationStatus::as_str),
                [
                    "not_evaluated",
                    "available",
                    "reference_unavailable",
                    "density_unavailable",
                    "central_solve_unavailable",
                    "topology_event",
                    "missing_molar_mass",
                    "thermochemistry_unavailable",
                    "nonpositive_log_argument",
                    "action_unavailable",
                    "nonfinite",
                    "inadmissible_trial",
                    "held_species"
                ]
            );
        }
        {
            use FitCovarianceStatus::*;
            assert_eq!(
                [
                    NotEvaluated,
                    Available,
                    NotConverged,
                    RankDeficient,
                    StabilityPenalty,
                    ActiveBound,
                    Unavailable,
                    MinimaxUnavailable,
                    MissingVarianceFactor,
                    SingularInformation,
                    IndefiniteInformation
                ]
                .map(FitCovarianceStatus::as_str),
                [
                    "not_evaluated",
                    "available",
                    "not_converged",
                    "rank_deficient",
                    "stability_penalty",
                    "active_bound",
                    "unavailable",
                    "minimax_unavailable",
                    "missing_variance_factor",
                    "singular_information",
                    "indefinite_information"
                ]
            );
        }
        use FitAcceptance::*;
        assert_eq!(
            [NotEvaluated, Pass, Fail, Unavailable].map(FitAcceptance::as_str),
            ["not_evaluated", "pass", "fail", "unavailable"]
        );
    }

    #[test]
    fn termination_and_acceptance_are_independent_of_publication() {
        use FitTermination::*;
        for (termination, status, reason) in [
            (NotRun, "invalid_setup", "not_run"),
            (StartRejected, "initial_evaluation_failed", "not_run"),
            (Failure, "failed", "failure"),
            (CallbackFailure, "failed", "user_failure"),
            (AllPinned, "converged", "convergence"),
            (Settled, "converged", "convergence"),
            (IterationLimit, "limit_reached", "no_convergence"),
            (TimeLimit, "limit_reached", "no_convergence"),
            (CeresLimit, "limit_reached", "no_convergence"),
            (IpoptSuccess, "converged", "native_stop"),
            (IpoptStop, "limit_or_failure", "native_stop"),
            (PointOnly, "point_evaluated", "not_run"),
        ] {
            let mut result: FitResult = FitResult {
                minimax: Some(MinimaxResult {
                    solver_status: "native_stop".into(),
                    ..Default::default()
                }),
                ..Default::default()
            };
            result
                .label(FitOutcome {
                    termination,
                    candidate: FitCandidate::Values,
                    acceptance: FitAcceptance::Unavailable,
                })
                .unwrap();
            assert_eq!(
                (&*result.status, &*result.termination, &*result.acceptance),
                (status, reason, "unavailable")
            );
            assert_eq!(result.settled(), matches!(termination, AllPinned | Settled));
            assert!(!result.usable);
        }
        let mut result: FitResult = FitResult {
            initial_cost: 2.,
            message: "missing density".into(),
            ..Default::default()
        };
        result
            .label(FitOutcome {
                termination: Settled,
                ..Default::default()
            })
            .unwrap();
        assert_eq!(result.status, "failed");
        assert_eq!(
            result.message,
            "the final point could not be evaluated: missing density"
        );
        assert_eq!((result.initial_cost, result.final_cost), (2., 0.));
        result
            .label(FitOutcome {
                termination: TimeLimit,
                candidate: FitCandidate::Usable,
                acceptance: FitAcceptance::Fail,
            })
            .unwrap();
        assert!(result.usable && !result.settled());
        assert_eq!(
            (&*result.status, &*result.acceptance),
            ("limit_reached", "fail")
        );
    }
}

/// Native records for the declared Engine. Fixed model structure is supplied
/// separately from the request's mutable parameter slots.
#[derive(Clone, Debug, Default)]
pub struct NativeFit;

#[derive(Clone, Debug, Default)]
pub struct NativeHydrationHold {
    pub reference: crate::observations::Observation,
    pub lower: f64,
    pub upper: f64,
    pub energy_tolerance: f64,
    pub diameter_tolerance: f64,
    pub maximum_iterations: usize,
}

#[derive(Clone, Debug, Default)]
pub struct EvaluatedChart {
    pub parameters: epcsaft_core::Parameters,
    pub active: Vec<epcsaft_props::ActiveParameter>,
    pub physical: Vec<f64>,
    pub map: Vec<f64>,
    pub holds: Vec<crate::hydration::HoldResult>,
    pub reaction_laws: CalibrationLaws,
}

impl Clone for crate::fit_measurement::InputReconciliation {
    fn clone(&self) -> Self {
        Self {
            values: self.values.clone(),
            corrections: self.corrections.clone(),
            penalties: self.penalties.clone(),
            residuals: self.residuals.clone(),
            jacobian: self.jacobian.clone(),
            row_groups: self.row_groups.clone(),
            column_groups: self.column_groups.clone(),
            column_inputs: self.column_inputs.clone(),
            output_cost: self.output_cost,
            input_cost: self.input_cost,
        }
    }
}

impl FitTypes for NativeFit {
    type SolverOptions = epcsaft_core::numerical_policy::SolverOptions;
    type Thermochemistry = epcsaft_props::ThermochemistryRecord;
    type Observation = crate::observations::Observation;
    type Hold = NativeHydrationHold;
    type Uncertainty = crate::fit_measurement::MeasurementUncertainty;
    type Reconciliation = crate::fit_measurement::InputReconciliation;
    type ParameterAction = epcsaft_props::actions::ResidualEnergyAction;
    type Convergence = epcsaft_core::convergence::Convergence;
    type VirialColumn = epcsaft_props::VirialParameterColumn;
    type Prediction = crate::observations::Prediction;
    type StabilityTrial = epcsaft_eq::declared::StabilityTrial;
    type Rank = epcsaft_core::convergence::NumericalRank;
    type Chart = EvaluatedChart;
}
pub type NativeFitRequest = FitRequest<NativeFit>;
pub type NativeFitResult = FitResult<NativeFit>;
pub type NativeTrialFailure = TrialFailure<NativeFit>;
pub type NativeStabilityTransition = StabilityTransition<epcsaft_eq::declared::StabilityTrial>;
