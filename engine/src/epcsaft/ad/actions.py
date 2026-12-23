"""Affine input charts and ordered contractions of native Engine actions."""

from collections.abc import Callable, Sequence
from copy import copy
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import isfinite, prod, sumprod
from typing import NamedTuple, cast

from .. import _core, equilibrium as eq
from .._units import si
from ..eos import (
    DensityActionDirection, DensityBranch, Mixture, PressureActionDirection,
    PropertyActionBatch, PropertyActionStatus, PropertyObservable, _branch,
)
from ..state_point import _CHART_PROPERTIES, _RESPONSE_PROPERTIES, _UNITS

type Vector = tuple[float, ...]
type Directions = tuple[Vector, ...]
type Batch = PropertyActionBatch | eq.SolvedStateActionBatch
_RESPONSE_UNITS = {_CHART_PROPERTIES[key]: _UNITS[key] or "1" for key in ("pressure", *_RESPONSE_PROPERTIES)}


class Axis(NamedTuple):
    """One input or output in physical units."""

    name: str
    unit: str


class ActionUnavailable(RuntimeError):
    """A refused read. The native record retains partial results and diagnostics."""

    def __init__(self, message: str, native: Batch | eq.EquilibriumResult) -> None:
        super().__init__(message)
        self.native = native


def _vector(values: Sequence[float], size: int) -> Vector:
    result = tuple(map(float, values))
    if len(result) != size or not all(map(isfinite, result)):
        raise ValueError(f"expected {size} finite coordinates")
    return result


def _read(batch: Batch, order: int) -> Vector:
    if isinstance(batch, PropertyActionBatch) and not batch.results:
        density = batch.molar_density
        if order == 1:
            density = batch.density_action[0] if batch.density_action else None
        elif order > 1:
            density = batch.density_mixed_action
        if density is None or not isfinite(density) or (order and batch.density_status != PropertyActionStatus.Available):
            raise ActionUnavailable(
                f"missing density at order {order}: {batch.density_status} {batch.density_message}".rstrip(), batch
            )
        return (density,)
    values = []
    for row in batch.results:
        value = row.action if order else row.value
        if value is None or not isfinite(value) or (
            order and row.status not in (PropertyActionStatus.Available, eq.SolvedStateActionStatus.Available)
        ):
            detail = getattr(row, "diagnostic_message", None) or getattr(batch, "density_message", "")
            raise ActionUnavailable(f"order {order}: {row.status} {detail}".rstrip(), batch)
        values.append(value)
    return tuple(values)


@dataclass(frozen=True, slots=True, eq=False)
class ActionMap:
    """A fixed model and branch with a reference point and ordered physical axes.

    Construct with density, pressure or solved. Each branches entry pairs the
    requested and returned density sides, in phase order. The density chart
    has no pressure root. Matrices have output rows and independent input columns.
    """

    point: Vector
    inputs: tuple[Axis, ...]
    outputs: tuple[Axis, ...]
    branches: tuple[tuple[DensityBranch, DensityBranch], ...]
    _evaluate: Callable[[Vector, tuple[Directions, ...]], Sequence[Vector]]

    def value(self, point: Sequence[float]) -> Vector:
        """Return the ordered central values."""
        return self.mixed(point)

    def mixed(self, point: Sequence[float], *directions: Sequence[float]) -> Vector:
        """Contract one native derivative with zero through three physical directions."""
        if len(directions) > 3:
            raise ValueError("actions support at most three directions")
        n = len(self.inputs)
        request = tuple(_vector(d, n) for d in directions)
        return self._evaluate(_vector(point, n), (request,))[0]

    def jvp(self, point: Sequence[float], tangent: Sequence[float]) -> Vector:
        """Apply the native first derivative to one physical tangent."""
        return self.mixed(point, tangent)

    def jacobian(self, point: Sequence[float], *directions: Sequence[float]) -> tuple[Vector, ...]:
        """Differentiate value or a mixed action, holding the supplied directions fixed."""
        if len(directions) >= 3:
            raise ValueError("a Jacobian adds one direction, actions support at most three")
        n = len(self.inputs)
        fixed = tuple(_vector(d, n) for d in directions)
        requests = tuple((*fixed, tuple(float(i == j) for j in range(n))) for i in range(n))
        columns = self._evaluate(_vector(point, n), requests)
        return tuple(zip(*columns, strict=True))

    def vjp(self, point: Sequence[float], cotangent: Sequence[float]) -> Vector:
        """Apply the transpose of the native column matrix to output weights."""
        weights = _vector(cotangent, len(self.outputs))
        return tuple(sumprod(weights, column) for column in zip(*self.jacobian(point), strict=True))


@dataclass(frozen=True, slots=True)
class _Composition:
    center: Vector
    charges: tuple[int, ...]
    balance: int | None
    counterion: int | None
    free: tuple[int, ...]

    @classmethod
    def chart(cls, model: Mixture, center: Sequence[float], fractions: bool) -> "_Composition":
        z = model.parameters.charge_numbers
        # Eliminate one fraction for normalization and one distinct charge
        # for neutrality. Absolute amounts have no normalization constraint.
        reverse = range(len(z) - 1, -1, -1)
        balance = next((i for i in reverse if not z[i]), len(z) - 1) if fractions else None
        reference = 0 if balance is None else z[balance]
        counterion = next((i for i in reverse if z[i] != reference), None)
        free = tuple(i for i in range(len(z)) if i not in (balance, counterion))
        return cls(_vector(center, len(z)), z, balance, counterion, free)

    def lift(self, coords: Vector, *, point: bool) -> Vector:
        dx = [0.0] * len(self.center)
        for i, value in zip(self.free, coords, strict=True):
            dx[i] = value - self.center[i] if point else value
        if (j := self.counterion) is not None:
            z = self.charges
            ref = 0 if self.balance is None else z[self.balance]
            dx[j] = -sum((z[i] - ref) * dx[i] for i in self.free) / (z[j] - ref)
        if self.balance is not None:
            dx[self.balance] = -sum(dx)
        if point:
            for dependent in (self.balance, self.counterion):
                if dependent is not None:
                    dx[dependent] += self.center[dependent]
            for i, value in zip(self.free, coords, strict=True):
                dx[i] = value
        return tuple(dx)


def _name(member: object) -> str:
    return cast(str, getattr(member, "name"))


def _property_axes(model: Mixture, observables: Sequence[PropertyObservable]) -> tuple[Axis, ...]:
    axes: list[Axis] = []
    for obs in observables:
        name = _name(obs)
        if obs == PropertyObservable.LogFugacityCoefficient:
            axes.extend(Axis(f"{name}[{c}]", "1") for c in model.component_ids)
        elif obs == PropertyObservable.BulkRelativePermittivity:
            axes.append(Axis(name, "1"))
        elif obs in _RESPONSE_UNITS:
            axes.append(Axis(name, _RESPONSE_UNITS[obs]))
        elif obs == PropertyObservable.MolarVolumeTemperatureDerivative:
            axes.append(Axis(name, "m^3/(mol K)"))
        elif obs == PropertyObservable.MolarVolumePressureDerivative:
            axes.append(Axis(name, "m^3/(mol Pa)"))
        else:
            axes.append(Axis(name, "J/mol" if name.endswith(("Enthalpy", "InternalEnergy")) else "J/(mol K)"))
    return tuple(axes)


def density(model: Mixture, T: float, rho: float, *, x: Sequence[float] | None = None,
            observables: Sequence[PropertyObservable]) -> ActionMap:
    """Use temperature, molar density and independent mole fractions."""
    return _properties(model, T, rho, x, None, observables)


def pressure(model: Mixture, T: float, P: float, *, phase: str, x: Sequence[float] | None = None,
             observables: Sequence[PropertyObservable]) -> ActionMap:
    """Use a fixed pressure branch. An empty selection requests molar density."""
    if phase not in ("liquid", "vapor"):
        raise ValueError("phase must be liquid or vapor")
    return _properties(model, T, P, x, phase, observables)


def _pressure_side(batch: PropertyActionBatch) -> DensityBranch:
    if batch.molar_density is None:
        raise ActionUnavailable(f"{batch.density_status}: {batch.density_message}", batch)
    side = batch.diagnostics.returned_branch
    if side == DensityBranch.Unspecified and batch.diagnostics.stable_root_count != 1:
        raise ActionUnavailable(
            "pressure branch not identified and no single root established. "
            f"{batch.density_status}: {batch.density_message}", batch
        )
    return side


def _properties(model: Mixture, T: float, coordinate: float, x: Sequence[float] | None,
                phase: str | None, observables: Sequence[PropertyObservable]) -> ActionMap:
    model, obs = copy(model), tuple(observables)
    if phase is None and not obs:
        raise ValueError("select at least one property observable")
    chart = _Composition.chart(model, model._composition(x), True)
    second = Axis("rho", "mol/m^3") if phase is None else Axis("P", "Pa")
    T, coordinate = float(si(T, "K", "T")), float(si(coordinate, second.unit, second.name))
    point = (T, coordinate, *(chart.center[i] for i in chart.free))
    inputs = (Axis("T", "K"), second, *(Axis(f"x[{model.component_ids[i]}]", "1") for i in chart.free))
    branches: tuple[tuple[DensityBranch, DensityBranch], ...] = ()
    if phase is not None:
        requested = _branch(phase)
        initial = model.pressure_actions(T, coordinate, x=chart.center, phase=phase, observables=obs, directions=[])
        returned = _pressure_side(initial)
        if returned not in (requested, DensityBranch.Unspecified):
            raise ActionUnavailable(f"branch_mismatch: requested {phase}, returned {returned}", initial)
        branches = ((requested, returned),)

    def evaluate(q: Vector, requests: tuple[Directions, ...]) -> Sequence[Vector]:
        composition = chart.lift(q[2:], point=True)
        order = len(requests[0])
        if phase is None:
            return [_read(model.density_actions(*q[:2], x=composition, observables=obs, directions=[
                DensityActionDirection(d[0], d[1], chart.lift(d[2:], point=False)) for d in directions
            ]), order) for directions in requests]
        paths = [[PressureActionDirection(d[0], d[1], chart.lift(d[2:], point=False)) for d in ds] for ds in requests]
        if len(paths) > 1 and len(paths[0]) == 1:
            batches = model.pressure_first_actions(*q[:2], x=composition, phase=phase, observables=obs,
                                                   directions=[ds[0] for ds in paths])
        else:
            batches = [model.pressure_actions(*q[:2], x=composition, phase=phase, observables=obs,
                                              directions=ds) for ds in paths]
        for batch in batches:
            side = _pressure_side(batch)
            if side != returned:
                raise ActionUnavailable(f"branch changed from {returned} to {side}", batch)
        return [_read(batch, order) for batch in batches]

    outputs = _property_axes(model, obs) if obs else (Axis("rho", "mol/m^3"),)
    return ActionMap(point, inputs, outputs, branches, evaluate)


def solved(model: Mixture, result: eq.EquilibriumResult, *,
           observables: Sequence[eq.SolvedStateObservable]) -> ActionMap:
    """Bind a declared equilibrium result, its fixed intensives and independent feed.

    The recorded declaration is copied by the Engine for each changed point.
    A free intensive remains a solved output. Targets and model parameters stay fixed.
    """
    model = copy(model)
    if not result.success or result.topology_event != eq.TopologyEvent.None_:
        raise ActionUnavailable(f"{result.topology_event}: {result.message}", result)
    declaration = result.declaration
    if declaration is None or not declaration.topology_declared or result.discovery is not None:
        raise ValueError("a recorded, declared equilibrium branch is required")
    if not result._belongs_to(model._model):
        raise ValueError("equilibrium result belongs to a different model")
    if declaration.feed.kind not in (_core.FeedKind.Amounts, _core.FeedKind.MoleFractions):
        raise ValueError("use an Amounts or MoleFractions feed for solved actions")
    fractions = declaration.feed.kind == _core.FeedKind.MoleFractions
    chart = _Composition.chart(model, declaration.feed.values, fractions)
    controls = [(i, v.value) for i, v in enumerate((declaration.temperature, declaration.pressure)) if not v.free]
    intensives = (Axis("T", "K"), Axis("P", "Pa"))
    prefix, unit = ("x", "1") if fractions else ("n", "mol")
    inputs = (*(intensives[i] for i, _ in controls),
              *(Axis(f"{prefix}[{model.component_ids[i]}]", unit) for i in chart.free))
    point = (*(v for _, v in controls), *(chart.center[i] for i in chart.free))
    if not inputs:
        raise ValueError("no independent temperature, pressure or feed coordinates")
    obs = tuple(observables)  # Native selectors are read-only.
    active = (0.0,) * len(model.active_parameter_values)
    compiled = eq.compile_problem(model, declaration)
    requested = tuple(_branch(_name(p.kind).lower()) for p in declaration.phases)
    returned = tuple(result.identified_phase_states(compiled))
    branches = tuple(zip(requested, returned, strict=True))
    if any(side not in (want, DensityBranch.Unspecified) for want, side in branches):
        raise ActionUnavailable(f"branch_mismatch: requested {requested}, returned {returned}", result)

    def direction(d: Vector) -> eq.SolvedStateActionDirection:
        tp = [0.0, 0.0]
        for k, (i, _) in enumerate(controls):
            tp[i] = d[k]
        return eq.SolvedStateActionDirection(tp[0], tp[1], chart.lift(d[len(controls):], point=False), active)

    def terms(d: Vector) -> list[tuple[float, eq.SolvedStateActionDirection]]:
        lifted = direction(d)
        j = chart.counterion
        if j is None:
            return [(1.0, lifted)]
        feed = lifted.feed_amounts_mol
        if not sum(z * Fraction(x) for z, x in zip(chart.charges, feed, strict=True) if z and x):
            return [(1.0, lifted)]
        # A rounded dependent increment cannot represent this neutral sum.
        # Scale each basis vector so even multivalent counterions lift exactly.
        ref = 0 if chart.balance is None else chart.charges[chart.balance]
        scale = float(abs(chart.charges[j] - ref))
        return [(x / scale, direction(tuple(scale if i == k else 0.0 for k in range(len(d)))))
                for i, x in enumerate(d) if x]

    # The native solved reader requires at least one direction, even for a primal read.
    zero = direction((0.0,) * len(point))
    initial = eq.solved_state_actions(compiled, result, eq.SolvedStateActionRequest(obs, [zero]))

    def evaluate(q: Vector, requests: tuple[Directions, ...]) -> Sequence[Vector]:
        system, state = compiled, result
        if q != point:
            moved = result.declaration
            assert moved is not None
            for k, (i, _) in enumerate(controls):
                (moved.temperature, moved.pressure)[i].value = q[k]
            moved.feed.values = list(chart.lift(q[len(controls):], point=True))
            system = eq.compile_problem(model, moved)
            state = eq.solve_equilibrium(model, moved, start=result, prepared=system)
            if not state.success or state.topology_event != eq.TopologyEvent.None_:
                raise ActionUnavailable(f"{state.topology_event}: {state.message}", state)
            sides = tuple(state.identified_phase_states(system))
            if sides != returned:
                raise ActionUnavailable(f"branch changed from {returned} to {sides}", state)
        order = len(requests[0])
        if len(requests) > 1 and order == 1:
            # Each Jacobian column has a single nonzero coordinate.
            axes = [term for (d,) in requests for term in terms(d)]
            batches = eq.solved_state_first_actions(system, state, obs, [v for _, v in axes])
            return [tuple(w * x for x in _read(batch, order)) for (w, _), batch in zip(axes, batches, strict=True)]

        def contract(ds: Directions) -> Vector:
            weights, values = [], []
            for combination in product(*(terms(d) for d in ds)):
                path = [v for _, v in combination] or [zero]
                batch = eq.solved_state_actions(system, state, eq.SolvedStateActionRequest(obs, path))
                values.append(_read(batch, order))
                weights.append(prod(w for w, _ in combination))
            if weights == [1.0]:
                return values[0]
            return tuple(sumprod(weights, row) for row in zip(*values, strict=True))

        return [contract(ds) for ds in requests]

    def axis(o: eq.SolvedStateObservable, unit: str) -> Axis:
        indices = str(o.phase) if o.component is None else f"{o.phase},{o.component}"
        prop = f"/{_name(o.property)}" if o.kind == eq.SolvedStateObservableKind.PhaseProperty else ""
        return Axis(f"{_name(o.kind)}[{indices}]{prop}", unit)

    outputs = tuple(axis(o, row.unit) for o, row in zip(obs, initial.results, strict=True))
    return ActionMap(point, inputs, outputs, branches, evaluate)
