"""Declare native phase, reaction and solid equilibrium calculations.

Use ``Problem`` with explicit temperature (K), pressure (Pa), feed basis and
phase kinds, then call ``solve_equilibrium`` with a fluid model. Solved free phase amounts use mol; pins use dimensionless feed fractions. Total enthalpy and entropy constraints use J
and J/K, respectively; neutral UV uses total internal energy in J and volume in m³ with both T and P free. A returned stopping reason and equation diagnostics
must be inspected before using a solution. Finite phase discovery without a
descent witness is not a global stability certificate (ALG-STABILITY).

Examples
--------
>>> from epcsaft.equilibrium import Free, Pinned
>>> Free(300.0).guess
300.0
>>> Pinned(0.0).value
0.0
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, NewType, cast

from .. import _core
from .._units import si
from .problem import (
    Fugacity, PartialPressure, WaterActivity, PH, Redox, HalfReaction, LoadingRatio, Titrant, OpenCondition, condition,
    _call,
    _index,
    _Model,
    Amounts,
    asl_record,
    IdealMoleFraction,
    reaction_activities,
    PhaseSnapshot,
    reaction_affinity,
    phase_transfer_driving_force,
    solid_activities,
    Continuation,
    Discover,
    Feed,
    Free,
    MassFractions,
    Molalities,
    MoleFractions,
    NeutralReference,
    Pinned,
    Phase,
    Problem,
    Reaction,
    SolvedStateActionDirection,
    Cage, CageHydrate, CageOnset, CageSelection, HydrateRefusal, GuestOccupancy, Saturated, Solid, cage_onsets,
    flash,
    tp_flash,
    critical_point,
    Homogeneous,
    Saturation,
    Lever,
    Quality,
    CloudSeed,
    CloudOptions,
    cloud_shadow_curve,
    PropertyDiagramOptions,
    property_diagram,
    property_point,
    PhaseSeed,
    DiagramSeed,
    CriticalSeed,
    LineOptions,
    DiagramOptions,
    MonitorOptions,
    AdjacentTemperature,
    binary_phase_diagram,
    ternary_phase_diagram,
    triple_point,
    melting_line,
    sublimation_line,
    critical_line,
    three_phase_line,
    azeotrope_line,
    critical_endpoint,
    global_phase_diagram,

    bubble_point,
    compile_problem,
    feed_composition,
    continue_equilibrium,
    trace_characteristic,
    dew_point,
    problem_from_mapping,
    solve_equilibrium,
    solve_equilibrium_starts,
    jacobian_table,
    solved_state_actions,
    solved_state_difference,
)
from .reaction_basis import generate_reaction_basis

# Native records also return base instances of these input types.
if TYPE_CHECKING:
    from .._core import BoundaryControls, ReactionLogPolynomial, ReactionReference
else:
    from .problem import BoundaryControls, ReactionLogPolynomial, ReactionReference

EquilibriumStart = _core.EquilibriumStart
EquilibriumWorkLimits = _core.EquilibriumWorkLimits
EquilibriumStartsResult = _core.EquilibriumStartsResult
inventory_bounds = _core.inventory_bounds
InventoryBound = _core.InventoryBound

EquilibriumResult = _core.EquilibriumResult
CoexistenceEnthalpyGap = _core.CoexistenceEnthalpyGap
BoundaryActions = _core.BoundaryActions
SolidBoundaryActions = _core.SolidBoundaryActions
BoundaryBranch = _core.BoundaryBranch
BoundaryEvent = _core.BoundaryEvent
BoundaryIndicator = _core.BoundaryIndicator
BoundaryKind = _core.BoundaryKind
BoundaryLocation = _core.BoundaryLocation
BoundaryPath = _core.BoundaryPath
BoundaryQuantity = _core.BoundaryQuantity
BoundarySide = _core.BoundarySide
BoundaryStatus = _core.BoundaryStatus
TopologyEvent = _core.TopologyEvent
BranchEndCondition = _core.BranchEndCondition
CharacteristicCurve = _core.CharacteristicCurve
CharacteristicCause = _core.CharacteristicCause
CharacteristicLevel = _core.CharacteristicLevel
CharacteristicPoint = _core.CharacteristicPoint
CharacteristicTrace = _core.CharacteristicTrace
PhaseKind = _core.PhaseKind
PropertyQuantity = _core.PropertyQuantity
LineStatus = _core.LineStatus
WorkLimit = _core.WorkLimit
PropertyPhase = _core.PropertyPhase
PropertyPoint = _core.PropertyPoint
PropertyCurve = _core.PropertyCurve
PolymerPhase = _core.PolymerPhase
CloudPoint = _core.CloudPoint
LeanBound = _core.LeanBound
CloudArm = _core.CloudArm
CriticalPassage = _core.CriticalPassage
CloudCurve = _core.CloudCurve
PropertyDiagram = _core.PropertyDiagram
EventPolicy = _core.EventPolicy
EventStatus = _core.EventStatus
TriplePoint = _core.TriplePoint
PureSolidPath = _core.PureSolidPath
SolidTransition = _core.SolidTransition
PhaseClosure = _core.PhaseClosure
LocusPoint = _core.LocusPoint
LocusStability = _core.LocusStability
ClosureStatus = _core.ClosureStatus
ReferenceUnavailable = _core.ReferenceUnavailable
Transition = _core.Transition
SpecialPoint = _core.SpecialPoint
EndpointSide = _core.EndpointSide
PhaseDiagramType = _core.PhaseDiagramType
SegmentResult = _core.SegmentResult
PhaseDiagramResult = _core.PhaseDiagramResult
GlobalDiagramResult = _core.GlobalDiagramResult
CriticalEndpointResult = _core.CriticalEndpointResult
Connectivity = _core.Connectivity
Classification = _core.Classification
PathEvent = _core.PathEvent
PathWork = _core.PathWork
PathRecord = _core.PathRecord
ArcTangent = _core.ArcTangent
TurningPoint = _core.TurningPoint
ArcAttempt = _core.ArcAttempt
MonitorEvidence = _core.MonitorEvidence
ContactBracket = _core.ContactBracket
DiagramBranch = _core.DiagramBranch
DiagramPoint = _core.DiagramPoint
DiagramSearch = _core.DiagramSearch
ContinuationResult = _core.ContinuationResult
# An envelope is a continuation with one local condition per accepted point.
EnvelopeResult = NewType("EnvelopeResult", ContinuationResult)
ContinuationStop = _core.ContinuationStop
SpinodalDeclaration = _core.SpinodalDeclaration
CriticalDeclaration = _core.CriticalDeclaration
EnvelopeCondition = _core.EnvelopeCondition
EnvelopeCoordinate = _core.EnvelopeCoordinate
ReferenceSourceBasis = _core.ReferenceSourceBasis
SpeciesReference = _core.SpeciesReference
NeutralReferenceStatus = _core.NeutralReferenceStatus
SolvedStateActionBatch = _core.SolvedStateActionBatch
SolvedStateActionDiagnostics = _core.SolvedStateActionDiagnostics
SolvedStateActionRequest = _core.SolvedStateActionRequest
SolvedStateActionResult = _core.SolvedStateActionResult
SolvedStateActionStatus = _core.SolvedStateActionStatus
SolvedStateObservable = _core.SolvedStateObservable
SolvedStateObservableKind = _core.SolvedStateObservableKind
EOS_STANDARD_STATE_ID = _core.EOS_STANDARD_STATE_ID
DrivingForce = _core.DrivingForce
DrivingForceStatus = _core.DrivingForceStatus
IDEAL_MOLE_FRACTION_STANDARD_STATE_ID = _core.IDEAL_MOLE_FRACTION_STANDARD_STATE_ID
IDEAL_MOLARITY_STANDARD_STATE_ID = _core.IDEAL_MOLARITY_STANDARD_STATE_ID
solved_state_first_actions = _core.solved_state_first_actions
cooling_onset = _core.cooling_onset
stability_grid = _core.stability_grid
stability_test = _core.stability_test
stability_test_global = _core.stability_test_global
GlobalStabilityReport = _core.GlobalStabilityReport
CertifiedOutcome = _core.CertifiedOutcome
StabilityInterval = _core.StabilityInterval
StabilityOptions = _core.StabilityOptions
PreparedSuppliedTrials = _core.PreparedSuppliedTrials


def stability_test_certified(
    model: _Model, temperature: float, pressure: float, composition: Sequence[float],
    density: float, *, boxes: int, candidates: Sequence[Sequence[float]] = (),
) -> CertifiedOutcome:
    """Test an exact single parent by interval subdivision at temperature [K] and pressure [Pa].

    Supply positive mole fractions in component order and a molar density root
    [mol/m³]. Optional candidate rows are partial densities [mol/m³]. Only
    certified_stable and certified_unstable establish a proof. See ALG-STABILITY.
    """
    return _call(model, _core.stability_test_certified, si(temperature, "K", "temperature"),
                 si(pressure, "Pa", "pressure"), composition, si(density, "mol/m**3", "density"),
                 boxes=boxes, candidates=candidates)


def prepare_supplied_trials(model: _Model, temperature: float, trials: list[_core.PhaseSpec]) -> PreparedSuppliedTrials:
    """Prepare ordered supplied points at temperature [K] for this fluid model."""
    return _call(model, _core.prepare_supplied_trials, si(temperature, "K", "temperature"), trials)


Quantity = _core.Quantity
ComparisonMode = _core.ComparisonMode
NumericalEstimate = _core.NumericalEstimate
ComparisonEligibility = _core.ComparisonEligibility
EquilibriumComparison = _core.EquilibriumComparison
EquilibriumNumericalEstimates = _core.EquilibriumNumericalEstimates
compare_equilibrium_quantity = _core.compare_equilibrium_quantity
project_numerical_estimate = _core.project_numerical_estimate


def equilibrium_numerical_estimates(model: _Model | IdealMoleFraction, result: EquilibriumResult) -> EquilibriumNumericalEstimates:
    return _call(model, _core.equilibrium_numerical_estimates, result)


type _Observable = str | tuple[str, str | int] | tuple[str, str | int, str | int] | SolvedStateObservable


def _action_system(
    model: _Model, result: EquilibriumResult, compiled: _core.CompiledSystem | None,
) -> tuple[_core.CompiledSystem, _core.EquilibriumProblem | None]:
    if not result._belongs_to(model._model):
        raise ValueError("equilibrium result belongs to a different model")
    declaration = result.declaration
    if compiled is None:
        if declaration is None:
            raise ValueError(f"equilibrium result has no recorded declaration: {result.message}")
        compiled = compile_problem(model, declaration)
    return compiled, declaration


def _observable(model: _Model, declaration: _core.EquilibriumProblem | None,
                compiled: _core.CompiledSystem, of: _Observable) -> SolvedStateObservable:
    if isinstance(of, SolvedStateObservable):
        return of
    kind_name, *indices = (of,) if isinstance(of, str) else of
    kind = getattr(SolvedStateObservableKind, kind_name)
    phase, component = indices + [None] * (2 - len(indices))
    if kind_name == "PotentialDifference" and isinstance(component, str):
        component = compiled._phase_names().index(component)
    if isinstance(phase, str):
        selector = "solid" if kind_name.startswith("Solid") else "phase"
        if kind_name in ("TitrantAmount", "ConditionValue"):
            selector = "titrant"
            names = [t.name for t in declaration.titrants] if declaration is not None else []
        elif selector == "solid":
            names = [spec.name for spec in declaration.solids] if declaration is not None else []
        else:
            names = [spec.name for spec in declaration.phases] if declaration is not None else compiled._phase_names()
        try:
            phase = names.index(phase)
        except ValueError as error:
            raise ValueError(f"unknown {selector} {phase!r}") from error
    component = _index(model.component_ids, component) if isinstance(component, str) else component
    return SolvedStateObservable(kind, phase, component)


def boundary_actions(
    model: _Model, event: BoundaryEvent, observables: Sequence[_Observable] | None = None,
    location: BoundaryLocation | None = None, *, compiled: _core.CompiledSystem | None = None,
) -> BoundaryActions:
    """Evaluate the requested sides of a supplied or located zero-amount boundary.

    Select observables as in derivative, using the pinned declaration on both
    sides. An empty sequence requests crossing evidence only. Side actions are
    per oriented unit arclength. A location request gives the change of its
    named coordinate per perturbation unit. Inspect event.status, each side's
    indicator and the separate location cause before using an action.
    """
    system, declaration = _action_system(model, event.boundary, compiled)
    reads = [_observable(model, declaration, system, of) for of in (() if observables is None else observables)]
    return _core.boundary_actions(system, event, reads, location)


def solid_boundary_actions(
    model: _Model, boundary: EquilibriumResult, weak_solid_names: Sequence[str], path: BoundaryPath,
    observables: Sequence[_Observable] | None = None, *, locators: Sequence[BoundaryControls] | None = None,
    locator_radii: BoundaryControls | None = None, compiled: _core.CompiledSystem | None = None,
) -> SolidBoundaryActions:
    """Resolve every incident branch at a pinned-zero TP solid boundary.

    List weak solids in declaration order. Supply one signed locator per independent
    equality or certified absolute locator radii. Both sides use the forward path
    coordinate. Multiply amount_slopes by feed_scale to recover molar slopes and
    multiply actions by path_rate for oriented arclength. Check status, complete,
    degenerate and nonunique before using a branch.
    """
    system, declaration = _action_system(model, boundary, compiled)
    reads = [_observable(model, declaration, system, of) for of in (() if observables is None else observables)]
    return _core.solid_boundary_actions(system, boundary, weak_solid_names, path, reads,
                                        () if locators is None else locators, locator_radii)


def derivative(
    model: _Model, result: EquilibriumResult,
    of: _Observable,
    wrt: str | tuple[str, str | int] | _core.SolvedStateActionDirection, *, compiled: _core.CompiledSystem | None = None,
) -> SolvedStateActionResult:
    """Read one exact first action using native observable and direction names.

    Observable tuples add a phase name or ordinal and optionally a component
    id or index. Solid observables take a solid name or ordinal. PhaseEnthalpy and
    SolidEnthalpy select extensive contributions in J on the system basis.
    TitrantAmount and ConditionValue select a titrant. PotentialDifference
    selects the measured phase followed by its voltage reference. Direction
    tuples select a feed component, active parameter, condition_targets by
    titrant, pressure_offsets_pa by fixed phase or phase_volumes_m3 by rigid
    phase. Each vector uses its own declaration order. A native observable
    or direction can be passed directly. Named directions use unit increments.
    By default, compile the declaration recorded by the solve.
    """
    compiled, declaration = _action_system(model, result, compiled)
    of = _observable(model, declaration, compiled, of)
    if not isinstance(wrt, _core.SolvedStateActionDirection):
        feed, active = [0.0] * len(model.component_ids), [0.0] * len(model._model.active_parameter_values)
        fields = dict(temperature_k=0.0, pressure_pa=0.0, feed_amounts_mol=feed, active_parameters=active)
        if isinstance(wrt, str):
            fields[wrt] = 1.0
        else:
            name, index = wrt
            if name in ("condition_targets", "pressure_offsets_pa", "phase_volumes_m3"):
                if declaration is None:
                    raise ValueError("missing equilibrium declaration")
                if name == "condition_targets":
                    names = [t.name for t in declaration.titrants]
                else:
                    names = [p.name for p in declaration.phases if p.pressure_offset_pa.free == (name == "phase_volumes_m3")]
                fields[name] = [0.] * len(names)
                if isinstance(index, str):
                    index = names.index(index)
            if name == "feed_amounts_mol" and isinstance(index, str):
                index = _index(model.component_ids, index)
            if not isinstance(index, int) or index < 0 or not isinstance(vector := fields.get(name), list) or index >= len(vector):
                raise ValueError(f"invalid {name} index {index!r}")
            vector[index] = 1.0
        wrt = SolvedStateActionDirection(**cast(dict[str, Any], fields))
    return solved_state_first_actions(compiled, result, [of], [wrt])[0].results[0]


__all__ = (
    "PhaseSeed",
    "DiagramSeed",
    "CriticalSeed",
    "LineOptions",
    "DiagramOptions",
    "MonitorOptions",
    "AdjacentTemperature",
    "binary_phase_diagram",
    "ternary_phase_diagram",
    "TriplePoint",
    "PureSolidPath",
    "SolidTransition",
    "PhaseClosure",
    "LocusPoint",
    "LocusStability",
    "ClosureStatus",
    "ReferenceUnavailable",
    "triple_point",
    "melting_line",
    "sublimation_line",
    "critical_line",
    "three_phase_line",
    "azeotrope_line",
    "critical_endpoint",
    "global_phase_diagram",
    "PhaseKind",
    "EventPolicy",
    "EventStatus",
    "Transition",
    "SpecialPoint",
    "EndpointSide",
    "PhaseDiagramType",
    "SegmentResult",
    "PhaseDiagramResult",
    "GlobalDiagramResult",
    "CriticalEndpointResult",
    "Connectivity",
    "Classification",
    "PathEvent",
    "PathWork",
    "PathRecord",
    "ArcTangent",
    "TurningPoint",
    "ArcAttempt",
    "MonitorEvidence",
    "ContactBracket",
    "DiagramBranch",
    "DiagramPoint",
    "DiagramSearch",

    "Quantity", "ComparisonMode", "NumericalEstimate", "ComparisonEligibility", "EquilibriumComparison",
    "EquilibriumNumericalEstimates", "compare_equilibrium_quantity", "equilibrium_numerical_estimates", "project_numerical_estimate",
    "Fugacity", "PartialPressure", "WaterActivity", "PH", "Redox", "HalfReaction", "LoadingRatio",
    "Titrant", "OpenCondition", "condition",
    "Amounts",
    "IdealMoleFraction",
    "reaction_activities",
    "PhaseSnapshot",
    "DrivingForce",
    "DrivingForceStatus",
    "reaction_affinity",
    "phase_transfer_driving_force",
    "solid_activities",
    "IDEAL_MOLE_FRACTION_STANDARD_STATE_ID",
    "IDEAL_MOLARITY_STANDARD_STATE_ID",
    "inventory_bounds",
    "InventoryBound",
    "cooling_onset",
    "stability_grid",
    "stability_test_global",
    "stability_test_certified",
    "GlobalStabilityReport",
    "CertifiedOutcome",
    "StabilityInterval",
    "stability_test",
    "StabilityOptions",
    "PreparedSuppliedTrials",
    "prepare_supplied_trials",
    "asl_record",
    "CharacteristicCurve",
    "CharacteristicCause",
    "CharacteristicLevel",
    "CharacteristicPoint",
    "CharacteristicTrace",
    "trace_characteristic",
    "Continuation",
    "ContinuationResult",
    "EnvelopeResult",
    "ContinuationStop",
    "CriticalDeclaration",
    "SpinodalDeclaration",
    "EnvelopeCondition",
    "EnvelopeCoordinate",
    "Discover",
    "EOS_STANDARD_STATE_ID",
    "EquilibriumResult",
    "CoexistenceEnthalpyGap",
    "EquilibriumStart",
    "EquilibriumWorkLimits",
    "EquilibriumStartsResult",
    "Feed",
    "Free",
    "MassFractions",
    "Molalities",
    "MoleFractions",
    "NeutralReference",
    "NeutralReferenceStatus",
    "SpeciesReference",
    "Pinned",
    "Phase",
    "Problem",
    "Reaction",
    "generate_reaction_basis",
    "ReactionLogPolynomial",
    "ReactionReference",
    "ReferenceSourceBasis",
    "Cage", "CageHydrate", "CageOnset", "CageSelection", "HydrateRefusal", "GuestOccupancy", "Saturated", "Solid", "cage_onsets",
    "SolvedStateActionBatch",
    "SolvedStateActionDiagnostics",
    "SolvedStateActionDirection",
    "SolvedStateActionRequest",
    "SolvedStateActionResult",
    "SolvedStateActionStatus",
    "SolvedStateObservable",
    "SolvedStateObservableKind",
    "BoundaryActions",
    "BoundaryBranch",
    "BoundaryControls",
    "BoundaryEvent",
    "BoundaryIndicator",
    "BoundaryKind",
    "BoundaryLocation",
    "BoundaryPath",
    "BoundaryQuantity",
    "BoundarySide",
    "BoundaryStatus",
    "TopologyEvent",
    "BranchEndCondition",
    "flash",
    "tp_flash",
    "critical_point",
    "Homogeneous",
    "Saturation",
    "Lever",
    "Quality",
    "CloudSeed",
    "CloudOptions",
    "cloud_shadow_curve",
    "PolymerPhase",
    "CloudPoint",
    "LeanBound",
    "CloudArm",
    "CriticalPassage",
    "CloudCurve",
    "PropertyDiagramOptions",
    "property_diagram",
    "property_point",
    "PropertyQuantity",
    "LineStatus",
    "WorkLimit",
    "PropertyPhase",
    "PropertyPoint",
    "PropertyCurve",
    "PropertyDiagram",
    "bubble_point",
    "compile_problem",
    "feed_composition",
    "continue_equilibrium",
    "dew_point",
    "problem_from_mapping",
    "solve_equilibrium",
    "solve_equilibrium_starts",
    "jacobian_table",
    "solved_state_actions",
    "solved_state_difference",
    "solved_state_first_actions",
    "boundary_actions",
    "solid_boundary_actions",
    "SolidBoundaryActions",
    "derivative",
)
