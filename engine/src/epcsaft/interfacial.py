"""Planar density-gradient theory for two coexisting neutral fluids."""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from . import _core
from .eos import Mixture


@dataclass(frozen=True)
class InterfaceLimits:
    """Initial interval count, number of mesh halvings and minimum tail lengths."""
    intervals: int = 64
    refinements: int = 3
    tail_lengths: float = 12.0


@dataclass(frozen=True)
class PlanarInterface:
    """A stationary local interface. Densities follow component_ids and z increases left to right."""
    sigma: float
    phases: tuple[str, str]
    component_ids: tuple[str, ...]
    z: list[float]
    densities: list[list[float]]
    endpoints: list[list[float]]
    branch: str
    origin: str
    actions: list[float]
    diagnostics: _core.InterfaceDiagnostics
    discovery: _core.DiscoveryRecord | None


def planar_interface(
    model: Mixture, result: _core.EquilibriumResult, *, phases: tuple[str | int, str | int],
    compiled: _core.CompiledSystem | None = None, profile: bool = True,
    directions: Sequence[_core.SolvedStateActionDirection] = (), limits: InterfaceLimits = InterfaceLimits(),
) -> PlanarInterface:
    """Compute planar tension (N/m), optionally returning z (m) and partial densities (mol/m³).

    Supply a solved saturation, VLE or LLE declaration and two phase names or
    ordinals. First actions follow solved-state directions in input order.
    The local profile and any recorded discovery search give no global certificate.
    See ALG-INTERFACIAL for the dimensionless residuals and refinement estimates.
    """
    from . import equilibrium as eq

    system, _ = eq._action_system(model, result, compiled)
    names = system._phase_names()
    if len(phases) != 2:
        raise ValueError("two phase names or indices required")
    pair = [names.index(p) if isinstance(p, str) else p for p in phases]
    if any(i < 0 or i >= len(names) for i in pair):
        raise ValueError("unknown phase index")
    tangents = []
    if directions:
        kind = _core.SolvedStateObservableKind
        read = _core.SolvedStateObservable
        observables = [read(kind.Temperature), read(kind.Pressure)]
        for i in pair:
            observables.append(read(kind.PhaseMolarDensity, i))
            observables.extend(read(kind.PhaseMoleFraction, i, j) for j in range(len(model.component_ids)))
        batches = eq.solved_state_first_actions(system, result, observables, list(directions))
        for direction, batch in zip(directions, batches, strict=True):
            values = []
            for row in batch.results:
                if row.action is None:
                    raise ValueError(f"unavailable endpoint tangent {row.status} {row.diagnostic_message}")
                values.append(row.action)
            tangents.append((direction.active_parameters or [0.] * len(model.active_parameter_values), values))
    native = _core.planar_interface(system, result, pair, tangents, limits.intervals,
                                    limits.refinements, limits.tail_lengths)
    geometric = native.diagnostics.rank == 1
    return PlanarInterface(
        native.sigma, (names[pair[0]], names[pair[1]]), tuple(model.component_ids[j] for j in native.support),
        native.z if profile else [], native.densities if profile else [], native.endpoints,
        "geometric" if geometric else "coupled",
        "midpoint of the influence coordinate" if geometric else "midplane normal to the bulk density difference",
        native.actions, native.diagnostics, result.discovery,
    )
