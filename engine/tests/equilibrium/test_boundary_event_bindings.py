"""Raw event transport at the 240 K CO2/N2 bubble used by boundary_event_checks."""
from typing import Any

import pytest

from epcsaft import DomainWarning, Mixture, Parameters, _core, equilibrium as eq
from tests.eos.test_neutral_properties import POLAR_CASES
from tests.eos.test_quadrupolar import _document as quadrupolar_document
from tests.equilibrium.test_neutral_phase_boundaries import bubble
from tests.native_inputs import same


def bubble_system() -> _core.CompiledSystem:
    names = POLAR_CASES["CO2_N2"]
    document = quadrupolar_document(names, True)
    document["domains"] = [{"domain_id": "pressure-test", "kind": "fit-range",
                            "pressure_max": 1, "pressure_unit": "bar"}]
    model = Mixture(Parameters.from_mapping(document, components=names))
    return eq.compile_problem(model, bubble(model, 240., (.95, .05), 5154111.945793322))


def test_bubble_actions_and_location(evidence: Any) -> None:
    compiled = bubble_system()
    with pytest.warns(DomainWarning):
        state = compiled.solve()
    warm = _core.SolvedStateActionDirection(1., 0., [0., 0.], [])
    drop = _core.SolvedStateActionDirection(0., -1., [0., 0.], [])
    event = _core.BoundaryEvent(_core.BoundaryKind.PhaseAppears, "V", state, _core.BoundaryPath(drop))
    assert event.before.declaration is None and event.after.declaration is None and event.bracket is None
    raise_pressure = _core.SolvedStateActionDirection(0., 1., [0., 0.], [])
    location = _core.BoundaryLocation("pressure_pa", lambda_=_core.BoundaryPath(raise_pressure), theta=_core.BoundaryPath(warm))
    kind = _core.SolvedStateObservableKind
    reads = [_core.SolvedStateObservable(kind.PhaseAmount, 1), _core.SolvedStateObservable(kind.PhaseMoleFraction, 1)]
    with pytest.warns(DomainWarning):
        result = _core.boundary_actions(compiled, event, reads, location)
    assert [(v.phase, v.value, v.bound) for v in result.domain_violations or ()] == [
        (0, state.pressure, 1e5), (1, state.pressure, 1e5)]
    assert result.event.status == _core.BoundaryStatus.Transverse
    assert result.event.center_radii is not None and result.event.center_radii.pressure_pa > 0
    left, right = result.event.before, result.event.after
    assert left.declaration is not None and [p.name for p in left.declaration.phases] == ["L"]
    assert right.declaration is not None and [p.name for p in right.declaration.phases] == ["L", "V"]
    assert left.indicator.quantity == _core.BoundaryQuantity.StationaryTPD
    assert right.indicator.quantity == _core.BoundaryQuantity.FluidAmountFraction
    for side, indicator in (("before", left.indicator), ("after", right.indicator)):
        assert indicator.resolved and indicator.status == _core.SolvedStateActionStatus.Available
        parts = (indicator.correction, indicator.floor, indicator.defect, indicator.center, indicator.inner, indicator.arithmetic)
        same(evidence, f"bubble/{side}/error", indicator.error, sum(parts), atol=0., rtol=1e-10)
    assert left.indicator.slope is not None and left.indicator.slope < 0
    assert right.indicator.slope is not None and right.indicator.slope > 0
    assert left.actions is not None and right.actions is not None
    assert left.actions.results[0].action == 0
    same(evidence, "bubble/vapor_mol_per_arc", right.actions.results[0].action, right.indicator.slope, rtol=1e-10)
    absent = left.actions.results[1]
    assert absent.action is absent.value is None and absent.status == _core.SolvedStateActionStatus.PhaseBoundaryNotDifferentiable
    assert right.actions.results[1].status == _core.SolvedStateActionStatus.Available
    assert result.location is not None and result.location.denominator.resolved
    assert result.location.lambda_.direction.pressure_pa == 1
    with pytest.warns(DomainWarning):
        pressure = _core.solved_state_first_actions(compiled, state, [_core.SolvedStateObservable(kind.Pressure)], [warm])
    assert pressure[0].results[0].action is not None
    same(evidence, "bubble/pressure_pa_per_k", result.location.action, pressure[0].results[0].action, rtol=1e-10)


def test_explicit_empty_branch_and_foreign_model() -> None:
    compiled = bubble_system()
    with pytest.warns(DomainWarning):
        state = compiled.solve()
    path = _core.BoundaryPath(_core.SolvedStateActionDirection(0., -1., [0., 0.], []), lever=0., arclength=2.)
    event = _core.BoundaryEvent(_core.BoundaryKind.PhaseAppears, "V", state, path,
                                before=_core.BoundaryBranch(_core.EquilibriumProblem()), side=_core.BoundarySide.After,
                                bracket=(-1., 1.), locator_radii=_core.BoundaryControls(0., 1., [0., 0.]))
    with pytest.warns(DomainWarning):
        result = _core.boundary_actions(compiled, event, [])
    refused = result.event
    assert refused.status == _core.BoundaryStatus.InconsistentEventSide and refused.cause == "inconsistent_event_side"
    assert refused.before.declaration is not None and refused.before.declaration.phases == []
    assert refused.after.declaration is None and result.location is None
    assert refused.before.actions is None and refused.after.actions is None
    assert (refused.path.lever, refused.path.arclength, refused.bracket) == (0., 2., (-1., 1.))
    assert refused.locator_radii is not None and refused.locator_radii.pressure_pa == 1. and refused.locator is None
    foreign = _core.boundary_actions(bubble_system(), event, [])
    assert foreign.event.status == _core.BoundaryStatus.Unavailable and foreign.event.cause == "central_solve_unavailable"
    assert foreign.domain_violations is None
