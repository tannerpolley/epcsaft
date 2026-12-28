"""Passive Python declarations and owned read-only projections of native records."""
from copy import deepcopy as _snapshot
from dataclasses import (
    Field as _Field, FrozenInstanceError as _FrozenInstanceError, KW_ONLY as _kw,
    MISSING as _missing, _DataclassParams, _FIELD, _HAS_DEFAULT_FACTORY,
    field as _field, replace as _replace,
)
from reprlib import recursive_repr as _recursive_repr


@_recursive_repr()
def _repr(self):
    values = ", ".join(f"{key}={getattr(self, key)!r}" for key in self.__dataclass_fields__)
    return f"{type(self).__qualname__}({values})"


def _equal(self, other):
    if type(self) is not type(other):
        return NotImplemented
    return self is other or all(getattr(self, k) == getattr(other, k) for k in self.__dataclass_fields__)


def _state(self):
    return [getattr(self, key) for key in self.__dataclass_fields__]


def _restore(self, values):
    for key, value in zip(self.__dataclass_fields__, values):
        object.__setattr__(self, key, value)


def _frozen(self, name, *args):
    raise _FrozenInstanceError(f"cannot {'assign to' if args else 'delete'} field {name!r}")


class _Signature:
    """Build introspection metadata only when a caller requests it."""
    def __get__(self, obj, cls):
        if "__dataclass_fields__" not in vars(cls):
            raise AttributeError("__signature__")
        from inspect import Parameter, Signature
        parameters = []
        for key, field in cls.__dataclass_fields__.items():
            if not field.init:
                continue
            kind = Parameter.KEYWORD_ONLY if field.kw_only else Parameter.POSITIONAL_OR_KEYWORD
            default = field.default if field.default is not _missing else Parameter.empty
            if field.default_factory is not _missing:
                default = _HAS_DEFAULT_FACTORY
            parameters.append(Parameter(key, kind, default=default, annotation=field.type))
        return Signature(parameters, return_annotation=None)


def _slots(name, base, ns, *, frozen=False, kw_only=False, declaration=False):
    """Share methods across the binding records instead of compiling each class."""
    ns["__dataclass_params__"] = _DataclassParams(
        init=True, repr=True, eq=True, order=False, unsafe_hash=False, frozen=frozen,
        match_args=True, kw_only=kw_only, slots=True, weakref_slot=False,
    )
    if not declaration and "__new__" not in ns:
        ns["__signature__"] = _Signature()
    fields = getattr(base, "__dataclass_fields__", {}).copy()
    slots = []
    for key, annotation in ns["__annotations__"].items():
        if annotation is _kw:
            kw_only = True
            continue
        default = ns.pop(key, _missing)
        field = default if isinstance(default, _Field) else _field(default=default)
        # dataclasses.fields and replace identify ordinary fields by this marker.
        field.name, field.type, field.kw_only, field._field_type = key, annotation, kw_only, _FIELD
        fields[key] = field
        slots.append(key)

    positional = tuple(k for k, f in fields.items() if f.init and not f.kw_only)
    assign = object.__setattr__ if frozen else setattr

    def initialize(self, *args, **kwargs):
        if len(args) > len(positional):
            raise TypeError(f"{name} takes at most {len(positional)} positional arguments")
        for key, value in zip(positional, args):
            if key in kwargs:
                raise TypeError(f"multiple values for {key!r}")
            kwargs[key] = value
        for key, field in fields.items():
            if field.init and key in kwargs:
                value = kwargs.pop(key)
            elif field.default_factory is not _missing:
                value = field.default_factory()
            elif field.default is not _missing:
                value = field.default
            else:
                raise TypeError(f"missing required argument {key!r}")
            assign(self, key, value)
        if kwargs:
            raise TypeError(f"unexpected argument {next(iter(kwargs))!r}")

    def defaults(self):
        for key, field in fields.items():
            value = field.default if field.default_factory is _missing else field.default_factory()
            setattr(self, key, value)

    ns.update(__module__=__name__, __slots__=tuple(slots), __dataclass_fields__=fields,
              __match_args__=positional, __init__=defaults if declaration else initialize,
              __repr__=_repr, __eq__=_equal, __replace__=_replace)
    if frozen:
        ns.update(__setattr__=_frozen, __delattr__=_frozen, __getstate__=_state,
                  __setstate__=_restore, __hash__=lambda self: hash(tuple(_state(self))))
    return type(name, (base,), ns)


def _record(name, fields, base=object):
    keys = fields.split()
    return _slots(name, base, dict.fromkeys(keys) | {"__annotations__": dict.fromkeys(keys, object)},
                  frozen=True)


def _data(*, frozen=False, kw_only=False, declaration=False):
    def decorate(cls):
        ns = dict(vars(cls))
        ns.pop("__dict__", None)
        ns.pop("__weakref__", None)
        ns["__annotations__"] = cls.__annotations__
        return _slots(cls.__name__, cls.__base__, ns, frozen=frozen, kw_only=kw_only,
                      declaration=declaration)
    return decorate


_declaration = _data(declaration=True)


@_declaration
class FreeValue:
    free: bool = False
    value: float | None = None

    @staticmethod
    def fixed(value):
        out = FreeValue()
        out.value = value
        return out

    @staticmethod
    def variable(guess=None):
        out = FreeValue()
        out.free, out.value = True, guess
        return out


@_declaration
class PhaseSpec:
    name: str = ""
    kind: PhaseKind = PhaseKind.Liquid
    support: list = _field(default_factory=list)
    support_declared: bool = False
    amount: AmountSpec = _field(default_factory=AmountSpec)
    composition_guess: list = _field(default_factory=list)
    packing_guess: float | None = None
    pressure_offset_pa: FreeValue = _field(default_factory=lambda: FreeValue.fixed(0.))
    volume_m3: float | None = None
    confined_carriers: list = _field(default_factory=list)


@_declaration
class FeedSpec:
    kind: FeedKind = FeedKind.MoleFractions
    values: list = _field(default_factory=list)
    solvent: list = _field(default_factory=list)
    solvent_mass_kg: float = 1.0


# The native constructor starts in Amounts mode despite the field metadata.
_feed_initialize = FeedSpec.__init__


def _feed_init(self):
    _feed_initialize(self)
    self.kind = FeedKind.Amounts


FeedSpec.__init__ = _feed_init


@_declaration
class ReactionSpec:
    name: str = ""
    stoichiometry: list = _field(default_factory=list)
    equilibrium_constant: float | None = None
    affinity_j_per_mol: float | None = None
    correlation: ReactionLogPolynomial | None = None
    reference: ReactionReference | None = None


@_declaration
class PhaseSnapshot:
    temperature: float = 0.
    pressure: float = 0.
    kind: PhaseKind = PhaseKind.Liquid
    mole_fractions: list = _field(default_factory=list)
    support: list | None = None
    amount_mol: float | None = None
    standard_state_id: str | None = None


@_declaration
class StabilityOptions:
    mode: DiscoveryMode = DiscoveryMode.Full
    prepared_trials: object = None
    evaluate_supplied_trials: bool = False
    trials: list | None = None
    declaration_budget: int | None = None
    trial_budget: int | None = None
    standard_uncertainty_over_rt: list = _field(default_factory=list)
    plane_value_errors: bool = False
    retry_condensed_refusals: bool = False
    require_decided: bool = False
    phase_fraction: float | None = None


@_declaration
class CriticalDeclaration:
    density_guess_mol_per_m3: float = 0.
    mode_guess: list = _field(default_factory=list)


@_declaration
class SpinodalDeclaration(CriticalDeclaration):
    density_nodes: list = _field(default_factory=list)


@_declaration
class EnvelopeCondition:
    kind: EnvelopeCoordinate = EnvelopeCoordinate.LogTemperature
    component: int = 0
    target: float = 0.


FugacitySpec = _record("FugacitySpec", "phase species pa")
PartialPressureSpec = _record("PartialPressureSpec", "phase species pa")
WaterActivitySpec = _record("WaterActivitySpec", "phase solvent value")
PHSpec = _record("PHSpec", "phase hydrogen solvent value")
RedoxSpec = _record("RedoxSpec", "phase reaction nu_e standard_state_id solvent electrode_reference pe eh_v")
LoadingRatioSpec = _record("LoadingRatioSpec", "phase numerator denominator value")
type OpenConditionSpec = FugacitySpec | PartialPressureSpec | WaterActivitySpec | PHSpec | RedoxSpec | LoadingRatioSpec
TitrantSpec = _record("TitrantSpec", "name direction lower_mol upper_mol seed_mol condition")
ConditionEvaluation = _record("ConditionEvaluation", "actual raw residual raw_target_derivative")
ClosedResponse = _record("ClosedResponse", "matrix rank condition closed_condition")


@_declaration
class EquilibriumProblem:
    titrants: list = _field(default_factory=list)
    temperature: FreeValue = _field(default_factory=FreeValue)
    pressure: FreeValue = _field(default_factory=FreeValue)
    feed: FeedSpec = _field(default_factory=FeedSpec)
    phases: list = _field(default_factory=list)
    reactions: list = _field(default_factory=list)
    solids: list = _field(default_factory=list)
    discovery: StabilityOptions | None = None
    neutral_reference: NeutralReferenceDeclaration | None = None
    standard_gibbs_j_per_mol: list = _field(default_factory=list)
    topology_declared: bool = True
    prescribed_liquid_composition: list | None = None
    critical: CriticalDeclaration | None = None
    spinodal: SpinodalDeclaration | None = None
    envelope: EnvelopeCondition | None = None
    azeotrope: bool = False
    enthalpy_j: float | None = None
    entropy_j_per_k: float | None = None
    internal_energy_j: float | None = None
    volume_m3: float | None = None
    enthalpy_j_per_mol: float | None = None
    entropy_j_per_mol_k: float | None = None
    internal_energy_j_per_mol: float | None = None
    volume_m3_per_mol: float | None = None
    _row: float | None = None

    @property
    def solver_options(self):
        return _row_options(self._row)

    @solver_options.setter
    def solver_options(self, mapping):
        self._row = _row_override(mapping)

    @property
    def row_tolerance(self):
        return self.solver_options[0]["value"]

    @row_tolerance.setter
    def row_tolerance(self, value):
        self.solver_options = None if value is None else {"EQUILIBRIUM_ROW_RESIDUAL": value}


def _copied(cls, name):
    """Match value semantics for vectors of bound declarations."""
    slot = getattr(cls, name)
    setattr(cls, name, property(lambda obj: _snapshot(slot.__get__(obj)),
                                lambda obj, value: slot.__set__(obj, _snapshot(value))))


for _name in ("phases", "reactions", "solids", "titrants"):
    _copied(EquilibriumProblem, _name)
_copied(StabilityOptions, "trials")


@_data(kw_only=True)
class ContinuationOptions:
    def __new__(cls, **kwargs):
        required = {"initial_step", "minimum_step", "max_steps", "max_retries_per_step"}
        if kwargs and not required.issubset(kwargs):
            missing = ", ".join(sorted(required.difference(kwargs)))
            raise TypeError(f"missing continuation controls {missing}")
        return object.__new__(cls)

    initial_step: float = 0.
    minimum_step: float = 0.
    max_steps: int = 0
    max_retries_per_step: int = 0
    envelope_max_log_step: float = 0.
    envelope_straddle: float = 0.
    parameterization: str = "natural"
    maximum_step: float | None = None
    resolution: float | None = None
    max_refinements: int = 32
    initial_axis: str | None = None
    sign: float = 1.0
    temperature_bounds: tuple[float, float] | None = None
    pressure_bounds: tuple[float, float] | None = None
    straddle: bool = True
    event_policy: EventPolicy | None = None
    monitor: "MonitorOptions | None" = None
    max_branches: int = 8
    max_subsets: int = 16
    work_limits: "EquilibriumWorkLimits | None" = None


@_declaration
class ContinuationRequest:
    start_problem: EquilibriumProblem = _field(default_factory=EquilibriumProblem)
    target_problem: EquilibriumProblem = _field(default_factory=EquilibriumProblem)
    start_result: object = None
    options: ContinuationOptions = _field(default_factory=ContinuationOptions)
    parameter_targets: list = _field(default_factory=list)


@_declaration
class CharacteristicRequest:
    curve: CharacteristicCurve = CharacteristicCurve.Zeno
    composition: list = _field(default_factory=list)
    scales: tuple = (0., 0.)
    lower: tuple = (0., 0.)
    upper: tuple = (0., 0.)
    start: tuple = (0., 0.)
    end: tuple = (0., 0.)
    direction: tuple = (0., 0.)
    options: ContinuationOptions = _field(default_factory=ContinuationOptions)
    tolerance: float = _field(default_factory=lambda: _row_options(None)[0]["value"])


@_data(kw_only=True)
class EquilibriumStart:
    coordinates: list = _field(default_factory=list)
    amounts: list = _field(default_factory=list)
    compositions: list = _field(default_factory=list)
    packing_fractions: list = _field(default_factory=list)
    temperature: float | None = None
    pressure: float | None = None
    previous: object = None


@_data(kw_only=True)
class EquilibriumWorkLimits:
    attempts: int | None = None
    iterations: int | None = None
    attempt_iterations: int | None = None
    seconds: float | None = None
    attempt_seconds: float | None = None


@_data()
class SolvedStateActionDirection:
    temperature_k: float
    pressure_pa: float
    feed_amounts_mol: list
    active_parameters: list
    reaction_coefficients: list = _field(default_factory=list)
    enthalpy_j: float = 0.
    entropy_j_per_k: float = 0.
    volume_m3: float = 0.
    internal_energy_j: float = 0.
    _: _kw
    enthalpy_j_per_mol: float = 0.
    entropy_j_per_mol_k: float = 0.
    volume_m3_per_mol: float = 0.
    internal_energy_j_per_mol: float = 0.
    condition_targets: list = _field(default_factory=list)
    pressure_offsets_pa: list = _field(default_factory=list)
    phase_volumes_m3: list = _field(default_factory=list)
    solid_log_k: list = _field(default_factory=list, init=False)

    def __setattr__(self, name, value):
        if name != "solid_log_k" and hasattr(self, name):
            raise AttributeError(f"{name} is read-only")
        object.__setattr__(self, name, value)


@_data(frozen=True)
class SolvedStateActionRequest:
    observables: list
    directions: list


@_data(frozen=True)
class BoundaryControls:
    temperature_k: float
    pressure_pa: float
    feed_amounts_mol: list


@_data(frozen=True)
class BoundaryBranch:
    declaration: object = None
    indicator: object = None
    actions: object = None
    path_rate: object = None


@_data(frozen=True)
class BoundaryPath:
    direction: SolvedStateActionDirection
    uncertainty: object = None
    lever: float | None = None
    arclength: float | None = None


@_data(frozen=True)
class BoundaryEvent:
    kind: BoundaryKind
    name: str
    boundary: EquilibriumResult
    path: BoundaryPath
    _: _kw
    before: BoundaryBranch = _field(default_factory=BoundaryBranch)
    after: BoundaryBranch = _field(default_factory=BoundaryBranch)
    side: BoundarySide = BoundarySide.Both
    bracket: tuple | None = None
    status: BoundaryStatus = BoundaryStatus.Supplied
    cause: str = ""
    locator_radii: BoundaryControls | None = None
    locator: BoundaryControls | None = None
    center_radii: object = _field(default=None, init=False)


@_data(frozen=True)
class BoundaryLocation:
    coordinate: str
    lambda_: BoundaryPath
    theta: BoundaryPath
    denominator: object = None
    numerator: object = None
    action: object = None
    cause: str = ""


class IpoptIterations:
    """Compatibility context for a backend without Ipopt iteration callbacks."""
    def __init__(self):
        self._active = False

    @property
    def records(self):
        return []

    def __enter__(self):
        if self._active:
            raise RuntimeError("capture is already active")
        self._active = True
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        if not self._active:
            raise RuntimeError("capture is not active")
        self._active = False
        return False
NeutralReferenceReactionDiagnostic = _record("NeutralReferenceReactionDiagnostic", "solver_options reaction_index terminal_contraction terminal_contraction_pressure_derivative terminal_contraction_pressure_second_derivative reference_pressure_pa status message diagnostics density_convergence")
GlobalStabilityReport = _record("GlobalStabilityReport", "full additional_witnesses restarts iterations evaluations unresolved exhausted")
StabilityInterval = _record("StabilityInterval", "lower upper")
CertifiedOutcome = _record("CertifiedOutcome", "verdict reason lower_bound delta boxes remaining_boxes rho distance enclosure")
StabilityOptimizer = _record("StabilityOptimizer", "success convergence iterations evaluations hessian_calls message")
DiscoveryRecord = _record("DiscoveryRecord", "mode termination unsearched declaration candidate rounds declarations declaration_roles declaration_attempt_coordinates work failures outer_points final_round face_changes completed message")
DriverAttempt = _record("DriverAttempt", "kind origin status limit topology_event residual_norm failure iterations evaluations hessian_calls")
SolidTest = _record("SolidTest", "ordinal status amount_mol saturation_index margin tied_with")
StabilityGridCoverage = _record("StabilityGridCoverage", "phase omitted_species nodes planned visited admitted rounding_bound h mapping_allowance worst_gap nearest_admitted cause uninformative")
StabilityGridResult = _record("StabilityGridResult", "raw_attempts ceiling coverage raw refined elapsed_seconds")
HelmholtzModeRecord = _record("HelmholtzModeRecord", "eigenvalues mode zero_band condition_estimate backward_error rank")
SpinodalBracket = _record("SpinodalBracket", "lower upper lower_eigenvalue upper_eigenvalue")
SpinodalSearch = _record("SpinodalSearch", "brackets finite_limits unresolved_densities lower upper seed geometric_cap evaluation_order evaluations")
SpinodalRecord = _record("SpinodalRecord", "search normalized_null_residual", HelmholtzModeRecord)
CriticalRecord = _record("CriticalRecord", "cubic", HelmholtzModeRecord)
EquilibriumNumericalEstimates = _record("EquilibriumNumericalEstimates", "loading basis cause source_reference_method rank dimension precision_bits threshold condition inverse_norm backward_error residuals row_terms row_inner row_floor physical_scale temperature pressure densities packing composition amounts")
InventoryBound = _record("InventoryBound", "species status termination maximum feed_normalized_amount log_fraction balance_residual normalization_residual lower_bound_residual witness amounts_mol finite_witness limiting supported floor lp_error finite_residual feasibility_termination")
PureSaturationResult = _record("PureSaturationResult", "status available message temperature_k pressure_pa liquid_density_mol_per_m3 vapor_density_mol_per_m3 first_derivative second_derivative gradient hessian")
SaturationValues = _record("SaturationValues", "rho_L rho_V P_sat")
SuperancillaryTemperatureQuery = _record("SuperancillaryTemperatureQuery", "value cause")
SuperancillaryPressureQuery = _record("SuperancillaryPressureQuery", "value cause")
SuperancillaryErrors = _record("SuperancillaryErrors", "discrepancy reference_uncertainty combined")
SuperancillaryStats = _record("SuperancillaryStats", "driver_solves intervals validation_points minimum_precision_bits maximum_precision_bits build_seconds")
SuperancillaryDomain = _record("SuperancillaryDomain", "T_min T_max P_min P_max T_critical P_critical rho_critical")
LinearSolveDiagnostics = _record("LinearSolveDiagnostics", "point_kind system reason residual_norm evaluation_floor jacobian_inverse_norm condition_estimate forward_error_estimate precision_bits refinement_iterations")
IpoptIterationRecord = _record("IpoptIterationRecord", "run iteration")
IpoptIteration = _record("IpoptIteration", "mode iteration line_search_trials objective inf_pr inf_du mu step_norm regularization alpha_du alpha_pr")
IpoptPoint = _record("IpoptPoint", "tnlp_coordinates coordinate_scale tnlp_lower_multipliers tnlp_upper_multipliers tnlp_constraint_multipliers declaration rows constraint_rows objective_factor")
IpoptDiagnostics = _record("IpoptDiagnostics", "last first_restoration_iteration initialization_return application_return restoration_entries callbacks warm_initialized predicted physical_amounts failed_point")
CriticalSearch = _record("CriticalSearch", "seeds results added_work scheduled budget_exhausted selected")
BubbleBranchEnd = _record("BubbleBranchEnd", "condition feed_bracket_mol limiting_feed_mol limiting_pressure_pa")
HeldSpecies = _record("HeldSpecies", "phase species fraction chemical_row complementarity response")
CoexistenceEnthalpyGap = _record("CoexistenceEnthalpyGap", "value temperature pressure liquid_composition vapor_composition quantity unit")
SolvedStateActionResult = _record("SolvedStateActionResult", "observable unit order value action status property_diagnostics diagnostic_message")
SolvedStateActionDiagnostics = _record("SolvedStateActionDiagnostics", "equation_count state_dimension maximum_energy_order state_factorizations linear_solves rank condition_estimate maximum_linear_residual central_residual central_floor")
SolvedStateActionBatch = _record("SolvedStateActionBatch", "domain_violations results diagnostics")
BoundaryIndicator = _record("BoundaryIndicator", "quantity value slope error correction floor defect center arithmetic inner status cause resolved")
BoundaryActions = _record("BoundaryActions", "event location domain_violations")
SolidBoundaryBranch = _record("SolidBoundaryBranch", "entering entering_names amount_slopes dual_slopes slope_errors rank backward_error degenerate path_rate actions cause")
SolidSolutionFamily = _record("SolidSolutionFamily", "vertices null_space invariants totals")
SolidBoundarySide = _record("SolidBoundarySide", "branches families complete degenerate nonunique cause")
SolidBoundaryActions = _record("SolidBoundaryActions", "boundary weak_solid_names forcing_h reduced_matrix_m feed_scale slope_basis center_radii before after status cause domain_violations")
DrivingForce = _record("DrivingForce", "status affinity_j_per_mol affinity_over_rt cause domain_violations")
ReactionActivities = _record("ReactionActivities", "phase_index reaction_index basis cause reference_pressure_pa log_quotient standard_pressure_pa log_pressure_quotient log_pressure_quotient_actions pressure_cause species")
StabilityMeasure = _record("StabilityMeasure", "report raw_minimum value uncertainty minimizing_trial minima cause event available")
DensityPathologyIsotherm = _record("DensityPathologyIsotherm", "temperature_k diagnostics loop_pairs")
DensityPathologyCriticalCandidate = _record("DensityPathologyCriticalCandidate", "temperature_bracket_k source_fold_indices result confirmed cause")
DensityPathologyReport = _record("DensityPathologyReport", "probe_pressure_pa isotherms critical_candidates additional_dense_loop multiple_critical_points partial stop")


# The Rust driver has no Ipopt diagnostics. Preserve unavailable records as None.
EquilibriumResult.ipopt_diagnostics = property(lambda self: None)
EquilibriumResult.recovered_ipopt_diagnostics = property(lambda self: None)
EquilibriumResult.critical_search = property(lambda self: self.__dict__.get("_critical_search"))
EquilibriumResult.rejected_reduction = property(lambda self: None)
EquilibriumResult.recovery_stability = property(lambda self: self.__dict__.get("_recovery_stability"))
EquilibriumResult.vanished_phase_stability = property(lambda self: self.__dict__.get("_vanished_phase_stability"))
ContinuationResult.ipopt_diagnostics = property(lambda self: None)
ContinuationResult.recovered_ipopt_diagnostics = property(lambda self: None)
ContinuationResult.first_numerical_failure = property(lambda self: None)
ContinuationResult.cause_convergence = property(lambda self: None)
ContinuationResult.rank_records = property(lambda self: [r for s in self.states for r in s.rank_records])
StabilityReport.first_numerical_failure = property(lambda self: None)
StabilityReport.last_rank = property(lambda self: None)


CriticalSearch = _record("CriticalSearch", "seeds results added_work scheduled selected budget_exhausted")

# These leaf declarations have only plain slots. Avoid pickle reconstruction
# on every value-copying getter, keeping deepcopy's per-snapshot alias memo.
def _slot_copy(cls):
    def copy_fields(self):
        if type(self) is not cls:  # Subclasses may have extra state or a custom reducer.
            return None
        def copy(memo):
            result = cls.__new__(cls)
            memo[id(self)] = result
            for name in cls.__slots__:
                try:
                    value = getattr(self, name)
                except AttributeError:
                    continue
                setattr(result, name, _snapshot(value, memo))
            return result
        return copy
    cls.__deepcopy__ = property(copy_fields)

for _cls in (PhaseSpec, ReactionSpec, FeedSpec, FreeValue):
    _slot_copy(_cls)


@_data(kw_only=True)
class MonitorOptions:
    cadence: int = 1
    searches: int = 10000
    trials: int = 100000
    phases: list | None = None


@_data()
class PhaseSeed:
    kind: PhaseKind | str
    composition: list
    density: float


@_data()
class DiagramSeed:
    temperature: float
    pressure: float
    phases: list


@_data()
class CriticalSeed:
    state: DiagramSeed
    mode: list = _field(default_factory=list)


@_data()
class AdjacentTemperature:
    kelvin: float
    error: float = 0.


def _line_controls():
    return ContinuationOptions(
        parameterization="arclength", initial_step=0.05, minimum_step=1e-6, max_steps=100,
        max_retries_per_step=10, envelope_max_log_step=0.05, envelope_straddle=0.01, straddle=False,
    )


@_data(kw_only=True)
class LineOptions:
    """Use an arclength section in K, Pa, or a composition lever."""
    arc: ContinuationOptions = _field(default_factory=_line_controls)
    floor: float = 1e-5
    monitor: MonitorOptions | None = None
    target: tuple[str, float] | None = None
    work_limits: EquilibriumWorkLimits | None = None


@_data(kw_only=True)
class DiagramOptions:
    line: LineOptions = _field(default_factory=LineOptions)
    feeds: list = _field(default_factory=list)
    seeds: list = _field(default_factory=list)
    discovery: StabilityOptions | None = None
    max_searches: int = 10
    max_branches: int = 30
    work_limits: EquilibriumWorkLimits | None = None

PathWork = _record("PathWork", "attempts iterations evaluations hessian_calls")

PathRecord = _record("PathRecord", "kind index")

ArcTangent = _record("ArcTangent", "direction metric pivot rank backward_error uncertainty")

TurningPoint = _record("TurningPoint", "coordinate sides best derivative extremum last_change location_error width second_derivative simple")

ArcAttempt = _record("ArcAttempt", "operation seed coordinate result status scaled_residual failure work factorizations searches trials subsets rank condition active_bounds")

MonitorScan = _record("MonitorScan", "state lineage report")

StationaryMinimum = _record("StationaryMinimum", "lineage trial distance error")

MonitorEvidence = _record("MonitorEvidence", "scans retired minima")

ContactBracket = _record("ContactBracket", "lineage bracket slopes errors distance")

PathPhase = _record("PathPhase", "pressure composition amount volume eta")

PathCenter = _record("PathCenter", "point temperature pressure feed feed_total phases present clamped parameter_actions")

EventSide = _record("EventSide", "declaration tangent center higher_order value slope error")

PathEvent = _record("PathEvent", "transition ordinal lineage bracket located distance before after status restart cause fixed_fluid fixed_solid")

LimitAction = _record("LimitAction", "actions tangent shadow_distance path_rate slope_errors")

LimitBatch = _record("LimitBatch", "order results maximum_backward_error rank condition used_adjoint maximum_energy_order linear_solves")

LimitValue = _record("LimitValue", "observable value action status diagnostic_message")

FluidLimitActions = _record("FluidLimitActions", "status before after")

SolidLimitActions = _record("SolidLimitActions", "event before_vertices after_vertices before after")

SolidLimitEvent = _record("SolidLimitEvent", "status forcing_h reduced_matrix_m before after")

LimitSide = _record("LimitSide", "incident regular_slopes")

SolidIncident = _record("SolidIncident", "status branches unresolved_amounts families subsets_examined singular_subsets")

SolidVertex = _record("SolidVertex", "entering amount_slopes dual_slopes backward_error grazing")

SolidFamily = _record("SolidFamily", "vertices rays null_space invariants totals")

DiagramBranch = _record("DiagramBranch", "seed sign trace duplicate_of incident work")
DiagramBranch.states = property(lambda self: self.trace.states)

DiagramPoint = _record("DiagramPoint", "kind seed result failure work")

DiagramSearch = _record("DiagramSearch", "feed result failure work")

DiagramDiscovery = _record("DiagramDiscovery", "candidate declarations declaration_roles failures unsearched descent_after_split declaration_attempt_coordinates rounds outer_points final_round vanished_rounds termination message declaration_invocations trial_invocations")

PureDiagramPoint = _record("PureDiagramPoint", "central temperature pressure liquid_density vapor_density gradient hessian tangent_condition backward_error")

PureAttempt = _record("PureAttempt", "component result failure work")

PhaseDiagramResult = _record("PhaseDiagramResult", "pure searches branches points failures exhausted work domain_violations")

CriticalEndpointResult = _record("CriticalEndpointResult", "result pair spectator adjacent side domain_violations")

DiagramNode = _record("DiagramNode", "kind index coordinate")

DiagramEdge = _record("DiagramEdge", "source to connection pair trace")

Connectivity = _record("Connectivity", "edges sides exhausted")

Classification = _record("Classification", "compatible unique undetermined")

CriticalLift = _record("CriticalLift", "component fraction result failure")

GlobalDiagramResult = _record("GlobalDiagramResult", "pure pure_failures lifts pure_connections endpoint_nodes sections lines endpoints graph classification failures exhausted work domain_violations")

PhaseClosure = _record("PhaseClosure", "density closure status")
LocusPoint = _record("LocusPoint", "transition stability closure")
ReferenceUnavailable = _record("ReferenceUnavailable", "bracket status cause")
PureSolidPath = _record("PureSolidPath", "path points end domain_violations")
PureSolidPath.work = property(lambda self: self.path.work)
PureSolidPath.states = property(lambda self: self.path.states)


@_data(kw_only=True)
class Homogeneous:
    """Temperature nodes with pressure or molar density, optionally broadcast."""
    temperature: list
    pressure: list | None = None
    molar_density: list | None = None
    branch: DensityBranch = DensityBranch.Unspecified


@_data(kw_only=True)
class Saturation:
    """Pure saturation tie at fixed temperature or pressure."""
    T: float | None = None
    P: float | None = None


@_data()
class Lever:
    """Pure two-phase line at a fixed molar property value."""
    quantity: PropertyQuantity
    value: float


@_data()
class Quality:
    """Fixed molar vapor fraction strictly between zero and one."""
    beta: float


def _property_controls():
    arc = _line_controls()
    arc.max_steps = 600
    return arc


@_data(kw_only=True)
class PropertyDiagramOptions:
    """Arclength, fixed-quality target, Full discovery and shared work limits."""
    arc: ContinuationOptions = _field(default_factory=_property_controls)
    target: tuple[str, float] | None = None
    discovery: StabilityOptions | None = None
    work_limits: EquilibriumWorkLimits | None = None


PropertyPhase = _record("PropertyPhase", "kind fraction state composition")
PropertyCurve = _record("PropertyCurve", "points point_failures path critical critical_failure status failure exhausted "
                                         "work domain_violations")
PropertyDiagram = _record("PropertyDiagram", "dome lines work domain_violations")


@_data()
class CloudSeed:
    """Polymer mass fraction and a feed-first two-phase seed."""
    xi: float
    state: DiagramSeed


@_data(kw_only=True)
class CloudOptions:
    """Interior mass-fraction bounds, both trace directions and one shared budget."""
    arc: ContinuationOptions = _field(default_factory=_line_controls)
    xi: tuple[float, float] = (1e-6, 1. - 1e-6)
    monitor: MonitorOptions | None = None
    max_branches: int = 30
    work_limits: EquilibriumWorkLimits | None = None

    _fixed_controls = ("straddle", "monitor", "event_policy", "initial_axis", "sign", "parameterization",
                       "max_branches", "max_subsets", "envelope_max_log_step", "work_limits", "target", "direction")


PolymerPhase = _record("PolymerPhase", "xi polymer_mass_fractions mn mw dispersity")
CloudPoint = _record("CloudPoint", "temperature pressure feed shadow")
LeanBound = _record("LeanBound", "phase species ln_x bound required residual")
CloudArm = _record("CloudArm", "seed trace points thresholds lean incident duplicate_of")
CloudArm.states = property(lambda self: self.trace.states)
CriticalPassage = _record("CriticalPassage", "from_arm critical xi far to")
CloudCurve = _record("CloudCurve", "arms critical junctions failures exhausted work domain_violations")
