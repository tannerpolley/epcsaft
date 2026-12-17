"""Mutable input declarations and immutable views of native regression results."""

from __future__ import annotations
from types import SimpleNamespace as _Request


@_declaration
class _Countercurrent:
    stages: list[EquilibriumProblem] = _field(default_factory=list)
    fixed_feeds: list[list[float]] = _field(default_factory=list)
    aqueous_transfer: list[list[float]] = _field(default_factory=list)
    organic_transfer: list[list[float]] = _field(default_factory=list)
    volume_m3: float = 0.0
    link_tolerance: float = 0.0
    max_sweeps: int = 0


@_declaration
class Observation:
    stability_options: StabilityOptions = _field(default_factory=StabilityOptions)
    pressure_reference: Optional[EquilibriumProblem] = None
    pressure_ratio: float = 1.0
    site: Optional[int] = None
    solvent: int | None = None
    negative_log10: bool = False
    log_terms: list[tuple[float, Observation]] = _field(default_factory=list)
    countercurrent: _Countercurrent | None = None
    basis_amount: float = 0.0
    loading_cap: float = 0.0
    loading_bounds: tuple[float, float] = (0, 0)
    loading_grid: list[float] = _field(default_factory=list)
    analytical_solute_molality: float = 0.0
    ion_indices: tuple[int, int] = (0, 0)
    stoichiometry: tuple[int, int] = (0, 0)
    molality: float = 0.0
    finite_solute_molalities: list[float] | None = None
    reference_composition: list[float] = _field(default_factory=list)
    electron_count: float = 0.0
    pure_branches: list[DensityBranch] = _field(default_factory=list)
    reaction: str = ""
    kind: ObservationKind = ObservationKind.Density
    temperature: float = 0.0
    pressure: float = 0.0
    composition: list[float] = _field(default_factory=list)
    branch: DensityBranch = DensityBranch.Unspecified
    problem: EquilibriumProblem = _field(default_factory=EquilibriumProblem)
    final_problem: EquilibriumProblem = _field(default_factory=EquilibriumProblem)
    feed_amount: float = 0.0
    phase: int = 0
    species: list[int] = _field(default_factory=list)
    denominator_phase: int = 0
    denominator_species: list[int] = _field(default_factory=list)
    mass_basis: bool = False
    observed: float = 0.0
    form: ResidualForm = ResidualForm.Difference
    scale: float = 1.0


@_declaration
class ReactionCoordinate:
    name: str = ""
    coefficient: ReactionCoefficient = ReactionCoefficient.A
    pivot_temperature: float = 0.0
    log_shifts: dict[str, float] = _field(default_factory=dict)


@_declaration
class CoordinateTarget:
    family: ParameterFamily = ParameterFamily.SegmentCount
    indices: list[int] = _field(default_factory=list)
    coefficient: float = 1.0


@_declaration
class Coordinate:
    targets: list[CoordinateTarget] = _field(default_factory=list)
    reaction: Optional[ReactionCoordinate] = None
    origin: float = 0.0
    scale: float = 1.0
    lower: float = -float("inf")
    upper: float = float("inf")


@_data(slots=True)
class DenseAffineBlock:
    targets: list[CoordinateTarget] = _field(default_factory=list)
    offset: list[float] = _field(default_factory=list)
    matrix: list[float] = _field(default_factory=list)


@_data(slots=True)
class CoordinateSet:
    coordinates: list[Coordinate] = _field(default_factory=list)
    dense: Optional[DenseAffineBlock] = None

    def physical(self, arg):
        return _physical(self, arg)

    def active(self):
        return _active(self)

    def tie(self):
        return _tie(self)

    def start(
        self, parameters, observations=(), thermochemistry=None, calibration_laws=None
    ):
        return _start(parameters, self, observations, thermochemistry, calibration_laws)


@_data(slots=True)
class FitLoss:
    kind: LossKind = LossKind.None_
    scale: float = 0.0


@_data(slots=True)
class GaussianPrior:
    coordinates: list[int] = _field(default_factory=list)
    mean: list[float] = _field(default_factory=list)
    covariance: list[float] = _field(default_factory=list)
    contrasts: list[list[float]] = _field(default_factory=list)


@_declaration
class MinimaxRequest:
    targets: list[int] = _field(default_factory=list)
    group_scales: list[float] = _field(default_factory=list)
    q: float = 0.0
    tolerance: float = 0.0
    activity_distance: float = 0.0
    margin: float = 0.0


@_declaration
class MeasuredInput:
    kind: MeasuredInputKind = MeasuredInputKind.Temperature
    species: int = 0
    sigma: float = 0.0
    lower: float = 0.0
    upper: float = 0.0
    unit: str = ""


@_declaration
class MeasurementGroup:
    rows: list[int] = _field(default_factory=list)
    inputs: list[MeasuredInput] = _field(default_factory=list)
    dependent_species: list[int] = _field(default_factory=list)
    feed_total_mol: float = 0.0


@_declaration
class MeasurementUncertainty:
    groups: list[MeasurementGroup] = _field(default_factory=list)
    output_sigma: list[float] = _field(default_factory=list)
    covariance: list[float] | None = None
    correlation: list[float] | None = None


@_data(frozen=True, slots=True)
class DifferentialEvolution:
    population: int
    generations: int
    differential_weight: float
    crossover: float


@_data(frozen=True, slots=True)
class GlobalFitControls:
    sampler: GlobalSampler
    sample_count: int
    seed: int
    de: DifferentialEvolution | None
    polish_count: int
    cluster_distance: float
    screen_evaluation_budget: int
    maximum_iterations: int
    maximum_elapsed_time_seconds: float


@_data(frozen=True, slots=True)
class EpsilonConstraint:
    primary: int
    levels: list[float]


@_data(frozen=True, slots=True)
class AugmentedChebyshev:
    weights: list[list[float]]
    augmentation: float


@_data(frozen=True, slots=True)
class DesignCandidate:
    observation: Observation
    weight: float = 1.0
    measurement_row: int | None = None


@_declaration
class HydrationHold:
    reference: Observation = _field(default_factory=Observation)
    lower: float = 0.0
    upper: float = 0.0
    energy_tolerance: float = 0.0
    diameter_tolerance: float = 0.0
    maximum_iterations: int = 0


@_declaration
class CheckGroup:
    name: str = ""
    rows: list[int] = _field(default_factory=list)
    metric: CheckMetric = CheckMetric.AbsoluteDifference
    maximum: float | None = None
    mean: float | None = None
    baseline: bool = False
    report_only: bool = False


HoldResult = _record(
    "HoldResult",
    "energy_error correction uncertainty derivative parameter_derivative iterations rank",
)
EvaluatedCoordinates = _record(
    "EvaluatedCoordinates", "parameters active physical map holds reaction_laws"
)
CheckResult = _record(
    "CheckResult",
    "name unit status rows failed_rows errors slopes maximum mean argmax maximum_threshold mean_threshold baseline_maximum baseline_mean report_only",
)
PredictionGradient = _record(
    "PredictionGradient",
    "value raw_minimum status message parameter_actions first_numerical_failure refusal_convergence central_value virial_columns",
)
TrialFailure = _record(
    "TrialFailure",
    "trial observation optimizer status message jacobian parameter_actions first_numerical_failure central_value convergence virial_columns",
)
ProjectedInformation = _record(
    "ProjectedInformation",
    "interest nuisance scales singular_values right_vectors information nuisance_rank rank rank_floor status",
)
ConditionalInformation = _record(
    "ConditionalInformation", "data tangent augmented augmented_tangent"
)
FitCovariance = _record(
    "FitCovariance",
    "assumption rank data_rank singular_values left_vectors right_vectors information_singular_values information_margin prior_variance_ratio prior_contrast_variance_ratio projected_gradient_norm objective_rows active_bounds optimizer base physical variance_factor sandwich_optimizer sandwich_physical sandwich_se_ratio status",
)
InputReconciliation = _record(
    "InputReconciliation",
    "values corrections penalties jacobian row_groups column_groups column_inputs output_cost input_cost",
)
MinimaxRow = _record(
    "MinimaxRow", "kind row group metric sign threshold scale auxiliary members"
)
MinimaxResult = _record(
    "MinimaxResult",
    "availability application_status solver_status linear_solver feasible stationary t target_maximum gap primal stationarity dual_sign complementarity point lower upper values physical_values jacobian multipliers physical_multipliers z_lower z_upper physical_z_lower physical_z_upper lower_distances upper_distances hold_multipliers full_stationarity root_errors slack_groups slack_rows active_lower active_upper hold_causes rows frozen_checks ipopt_diagnostics",
)
StabilityTransition = _record(
    "StabilityTransition",
    "observation previous_optimizer optimizer previous_trial trial previous_classification classification kind",
)
PredictionUncertainty = _record(
    "PredictionUncertainty",
    "value variance observation_status message sandwich_variance status",
)
RefitStart = _record(
    "RefitStart",
    "status termination message usable cost seconds projected_gradient_norm rank iterations residual_evaluations jacobian_evaluations optimizer physical active_lower active_upper first_failure stability_weighted_residuals information_margin negative_curvature covariance_status",
)
RefitRange = _record("RefitRange", "level missing_cutoff refit outer")
RefitStatistics = _record(
    "RefitStatistics", "missing mean standard_deviation bias ranges"
)
GlobalSample = _record("GlobalSample", "point cost status cause stage")
GlobalPolish = _record("GlobalPolish", "sample declared_start fit")
GlobalMinimum = _record("GlobalMinimum", "members best cost")
GlobalFitResult = _record(
    "GlobalFitResult",
    "samples generations de_requested_population successful_screen_samples selected polished minima screen_evaluations polish_evaluations declared_start_guarantee_established de_status best best_index budget_stop reproducible",
)
ProfilePoint = _record(
    "ProfilePoint",
    "q_k delta delta_scaled optimizer physical status termination message usable iterations trial_failures stability_cost stability_penalty_active F_PL",
)
ProfileLimit = _record("ProfileLimit", "bracket interpolated status")
ProfileInterval = _record("ProfileInterval", "threshold lower upper")
ProfileResult = _record(
    "ProfileResult",
    "base_q chi_square_calibrated time_limit_reached points intervals largest_delta lower_minimum_point profile_kind lower_minimum_found",
)
ParetoPoint = _record(
    "ParetoPoint",
    "message solver_status application_status iterations failures first_numerical_failure start optimizer physical f normalized primal stationarity dual_sign complementarity feasible stationary usable dominated ideal_improved duplicate_of status nondominated",
)
ParetoResult = _record(
    "ParetoResult",
    "anchors payoff ideal_estimate nadir_estimate scales no_tradeoff points stop",
)
LogTargetResult = _record(
    "LogTargetResult",
    "outcome failure target_kind data_term prior_term log_target column_roles gradient base_gradient status",
)
DesignScore = _record("DesignScore", "outcome failure row delta_d lambda_min g status")
DesignStep = _record("DesignStep", "candidate log_determinant lambda_min g")
DesignResult = _record(
    "DesignResult",
    "outcome failure rank log_determinant lambda_min g candidates predictions greedy status",
)
ObservationEvaluation = _record(
    "ObservationEvaluation",
    "stability_predictions data_cost stability_cost saturation_predictions first_numerical_failure first_numerical_failure_observation solver_options reconciliation state_densities reference_values predictions gradient optimizer_gradient residual_optimizer_gradient chart statuses",
)
AffineLoading = _record("AffineLoading", "initial direction lower upper seed pressure")
SaturationOperand = _record("SaturationOperand", "quantity value error")
SaturationCandidate = _record("SaturationCandidate", "state operands")
SaturationComparison = _record("SaturationComparison", "left right identity operands")
SaturationNode = _record(
    "SaturationNode",
    "loading mismatch slope state estimates action_cause prior_start driver_attempts action_seconds estimate_seconds local_estimates action_diagnostics",
)
SaturationSearch = _record(
    "SaturationSearch",
    "loading_cap refusal_convergence refused_operation grid nodes rejected_starts events candidates comparisons causes groups accepted first_numerical_failure brackets iterations evaluations hessian_calls attempts complete declaration work_at_entry uniqueness_scope detection_limits",
)


def global_fit(
    parameters,
    thermochemistry,
    coordinates,
    observations,
    weights,
    fit_controls,
    controls,
    holds,
    checks,
    baseline,
    singular_vectors,
    minimax,
    uncertainty,
    groups,
    priors,
    calibration_laws,
):
    return _global_fit(_Request(**locals()))


def pareto(
    parameters,
    thermochemistry,
    coordinates,
    observations,
    weights,
    controls,
    holds,
    minimax,
    uncertainty,
    priors,
    calibration_laws,
    objectives,
    method,
    tolerance,
    shared_iterations,
    shared_seconds,
):
    return _pareto(_Request(**locals()))


def score_design(
    parameters,
    thermochemistry,
    coordinates,
    observations,
    weights,
    controls,
    holds,
    minimax,
    uncertainty,
    priors,
    calibration_laws,
    point,
    candidates,
    prediction_set,
    greedy_count,
):
    return _score_design(_Request(**locals()))


def profile_likelihood(
    parameters,
    thermochemistry,
    coordinates,
    observations,
    weights,
    controls,
    base,
    coordinate,
    grid,
    thresholds,
    noise_scale,
    seconds,
    point_iterations,
    holds,
    checks,
    baseline,
    minimax,
    uncertainty,
    groups,
    priors,
    calibration_laws,
):
    return _profile_likelihood(_Request(**locals()))


def fit(
    parameters,
    thermochemistry,
    coordinates,
    observations,
    weights,
    controls,
    holds=(),
    checks=(),
    baseline=None,
    singular_vectors=False,
    starts=None,
    iterations=None,
    seconds=None,
    minimax=None,
    uncertainty=None,
    prediction_rows=(),
    groups=(),
    bootstrap=None,
    priors=(),
    calibration_laws=None,
):
    return _fit(_Request(**locals()))


def evaluate_coordinates(
    parameters, set, optimizer, holds, thermochemistry=None, solver_options=None
):
    return _evaluate_coordinates(_Request(**locals()))


def evaluate_checks(
    stored,
    observations,
    checks,
    baseline=None,
    solver_options=None,
    calibration_laws=None,
):
    return _evaluate_checks(_Request(**locals()))


def observations_at(
    parameters,
    coordinates,
    optimizer,
    holds,
    observations,
    errors,
    thermochemistry=None,
    solver_options=None,
    calibration_laws=None,
):
    return _observations_at(_Request(**locals()))


def evaluate_observations(
    parameters,
    coordinates,
    optimizer,
    holds,
    observations,
    thermochemistry=None,
    uncertainty=None,
    solver_options=None,
    calibration_laws=None,
):
    return _evaluate_observations(_Request(**locals()))


def evaluate_minimax(
    parameters,
    coordinates,
    optimizer,
    holds,
    observations,
    checks,
    baseline,
    minimax,
    thermochemistry=None,
    solver_options=None,
    calibration_laws=None,
):
    return _evaluate_minimax(_Request(**locals()))


class FitControls:
    __slots__ = (
        "maximum_iterations",
        "maximum_elapsed_time_seconds",
        "workers",
        "loss",
        "_options",
    )

    def __init__(
        self,
        *,
        maximum_iterations,
        maximum_elapsed_time_seconds,
        function_tolerance=0.0,
        gradient_tolerance=0.0,
        parameter_tolerance=0.0,
        workers=0,
        solver_options=None,
        loss=None,
    ):
        self.maximum_iterations = maximum_iterations
        self.maximum_elapsed_time_seconds = maximum_elapsed_time_seconds
        self.workers = workers
        self.loss = FitLoss() if loss is None else _snapshot(loss)
        self._options = dict(solver_options or {})
        for name, value in (
            ("FIT_FUNCTION_TOLERANCE", function_tolerance),
            ("FIT_GRADIENT_TOLERANCE", gradient_tolerance),
            ("FIT_PARAMETER_TOLERANCE", parameter_tolerance),
        ):
            if value:
                if name in self._options:
                    raise ParameterError(f"duplicate {name}")
                self._options[name] = value
        _fit_options(self._options)

    @property
    def solver_options(self):
        return _fit_options(self._options)

    def _tolerance(name):
        def get(self):
            return next(
                row["value"] for row in self.solver_options if row["name"] == name
            )

        def set(self, value):
            options = self._options.copy()
            if value:
                options[name] = value
            else:
                options.pop(name, None)
            _fit_options(options)
            self._options = options

        return property(get, set)

    function_tolerance = _tolerance("FIT_FUNCTION_TOLERANCE")
    gradient_tolerance = _tolerance("FIT_GRADIENT_TOLERANCE")
    parameter_tolerance = _tolerance("FIT_PARAMETER_TOLERANCE")


class LogTargetEvaluator:
    def __init__(
        self,
        parameters,
        thermochemistry,
        coordinates,
        observations,
        weights,
        controls,
        holds,
        minimax,
        uncertainty,
        priors,
        calibration_laws,
    ):
        self._native = _log_target(_Request(**locals()))

    def __call__(self, point):
        return self._native(point)


_SolvedObservation = _record(
    "_SolvedObservation",
    "success attempt requested_tolerance_met residual_norm coordinates temperature pressure amounts mole_fractions molar_densities packing_fractions solid_affinity_decades",
)
