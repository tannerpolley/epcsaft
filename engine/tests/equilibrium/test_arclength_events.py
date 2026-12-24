"""Public continuation controls, E1 folds and phase-set changes (#473)."""
from copy import copy
from dataclasses import replace

import pytest

from epcsaft import DomainWarning, ParameterError, _core
from epcsaft import equilibrium as eq
from tests.equilibrium.test_continuation import bubble, mixture
from tests.native_inputs import halite_in_water, held


def arc(axis: str = "pressure") -> eq.Continuation:
    return eq.Continuation(
        parameterization="arclength", initial_axis=axis, initial_step=0.05, minimum_step=1e-6,
        maximum_step=0.05, max_steps=600, max_retries_per_step=10, resolution=1e-6,
        temperature_bounds=(80., 400.), pressure_bounds=(1e4, 1e7),
    )


def test_natural_path_excludes_event_controls() -> None:
    model, start, end = mixture(), bubble(180.), bubble(180.25)
    options = eq.Continuation(initial_step=1., minimum_step=1., max_steps=1, max_retries_per_step=1)
    default = eq.continue_equilibrium(model, start, end, options)
    options.parameterization = "natural"
    explicit = eq.continue_equilibrium(model, start, end, options)
    assert default.success and explicit.success
    assert default.path_values == explicit.path_values == [0., 1.]
    assert not default.monitor.scans and not any(a.trials for a in default.attempt_log)
    controls = arc()
    controls.sign, controls.max_refinements, controls.straddle = -1., 16, False
    controls.max_branches, controls.max_subsets = 2, 4
    for key in ("temperature_bounds", "pressure_bounds", "initial_axis", "maximum_step", "resolution",
                "sign", "max_refinements", "straddle", "max_branches", "max_subsets"):
        invalid = copy(options)
        setattr(invalid, key, getattr(controls, key))
        assert eq.continue_equilibrium(model, start, end, invalid).stop == eq.ContinuationStop.invalid_path
    options.event_policy = eq.EventPolicy.Stop
    assert eq.continue_equilibrium(model, start, end, options).stop == eq.ContinuationStop.invalid_path
    options.event_policy, options.monitor = None, eq.MonitorOptions()
    assert eq.continue_equilibrium(model, start, end, options).stop == eq.ContinuationStop.invalid_path


def test_path_actions_require_physical_replay() -> None:
    model = mixture()
    path = eq.continue_equilibrium(model, bubble(180.), bubble(180.25), arc("temperature"))
    state = path.states[-1]
    assert state.declaration is not None
    compiled = eq.compile_problem(model, state.declaration)
    with pytest.raises(ParameterError, match="solve_equilibrium.*start=state"):
        eq.derivative(model, state, "Pressure", "temperature_k")
    with pytest.raises(ParameterError, match="solve_equilibrium.*start=state"):
        eq.stability_test(compiled, state)
    replay = eq.solve_equilibrium(model, state.declaration, start=state)
    assert replay.success and replay.pressure == pytest.approx(state.pressure, rel=1e-10)
    assert eq.derivative(model, replay, "Pressure", "temperature_k").action is not None
    assert eq.stability_test(compiled, replay).parent_coordinates


def test_unsupported_arc_requests_refused_before_tracing() -> None:
    model, start = mixture(), bubble(180.)
    parameter = eq.continue_equilibrium(model, start, start, arc(), parameter_targets=[0.01])
    spinodal = eq.SpinodalDeclaration()
    spinodal.density_guess_mol_per_m3 = 4000.
    spinodal.density_nodes = [100. * 200. ** (k / 80) for k in range(81)]
    cell = replace(start, T=250., phases=[eq.Phase("F", kind="liquid")], spinodal=spinodal)
    for path in (parameter, eq.continue_equilibrium(model, cell, cell, arc())):
        assert path.stop == eq.ContinuationStop.invalid_path and not path.states
    options = arc()
    options.work_limits = eq.EquilibriumWorkLimits(attempt_seconds=1.)
    with pytest.raises(ParameterError, match="attempt_seconds"):
        eq.continue_equilibrium(model, start, start, options)


def envelope(attempts: int | None = None) -> eq.ContinuationResult:
    start = replace(bubble(180.), T=eq.Free(175.), P=1e5, phases=[
        eq.Phase("L", kind="liquid", amount=eq.Pinned(0.)), eq.Phase("V", kind="vapor")])
    options = arc()
    options.straddle = True
    options.envelope_max_log_step, options.envelope_straddle = 0.05, 0.01
    options.work_limits = eq.EquilibriumWorkLimits(attempts=attempts)
    return eq.continue_equilibrium(mixture(), start, start, options)


def test_e1_single_trace_crosses_both_maxima_and_retrograde_dew_sections() -> None:
    path = envelope()
    assert path.success and path.stop == eq.ContinuationStop.reached_target
    assert path.domain_violations is None
    assert path.work.attempts >= len(path.states) and path.attempt_log
    assert all(a.trials == a.searches == 0 for a in path.attempt_log)
    assert len(path.tangents) == len(path.distance) == len(path.states)
    assert path.distance[0] == 0. and all(b > a for a, b in zip(path.distance, path.distance[1:]))
    for tangent in path.tangents:
        norm2 = sum(w * x * x for w, x in zip(tangent.metric, tangent.direction, strict=True))
        assert abs(norm2 - 1.) <= 1e-10
    assert sorted(t.coordinate for t in path.turns) == ["pressure", "temperature"]
    assert all(t.simple and t.second_derivative < 0 for t in path.turns)
    critical, = path.critical_points
    assert critical.temperature is not None
    section = (critical.temperature + next(t.extremum for t in path.turns if t.coordinate == "temperature")) / 2
    # Re-solve both dew sections independently inside the traced pressure brackets.
    pressures = []
    model = mixture()
    states = path.states
    for a, b in zip(states, states[1:]):
        assert a.temperature is not None and b.temperature is not None
        if (a.temperature - section) * (b.temperature - section) < 0:
            assert a.pressure is not None and b.pressure is not None
            dew = replace(bubble(section), P=eq.Free(a.pressure), phases=[
                eq.Phase("L", kind="liquid", amount=eq.Pinned(0.), composition_guess=a.phase_mole_fractions(0)),
                eq.Phase("V", kind="vapor")])
            point = eq.solve_equilibrium(model, dew)
            assert point.success and point.pressure is not None, point.message
            assert min(a.pressure, b.pressure) < point.pressure < max(a.pressure, b.pressure)
            pressures.append(point.pressure)
    low, high = pressures
    assert low < high


def test_attempt_limit_keeps_accepted_prefix() -> None:
    path = envelope(8)
    assert not path.success and path.stop == eq.ContinuationStop.budget_exhausted
    assert path.exhausted == "Driver(Attempts)" and path.work.attempts == 8 and path.attempt_log
    assert len(path.states) > 1 and all(s.success for s in path.states)


@pytest.mark.parametrize("policy", [eq.EventPolicy.Cross, eq.EventPolicy.Stop])
def test_monitored_dew_reconstructs_incipient_and_restart_phases(policy: eq.EventPolicy) -> None:
    start = replace(bubble(200.), P=4e5, phases=[eq.Phase("V", kind="vapor")],
                    feed=eq.Amounts({"methane": 2., "ethane": 2.}))
    options = arc()
    options.event_policy = policy
    options.monitor = eq.MonitorOptions(cadence=5, searches=1000, trials=1000,
                                        phases=[eq.Phase("L", kind="liquid")])
    model = mixture()
    path = eq.continue_equilibrium(model, start, replace(start, P=1e6), options)
    assert path.monitor.scans and path.monitor.minima and any(a.trials for a in path.attempt_log)
    event, = path.events
    assert event.transition == eq.Transition.FluidAppears
    assert len(event.before.declaration.phases) == 1 and len(event.after.declaration.phases) == 2
    located = (path.states if event.located.kind == "accepted" else path.auxiliary)[event.located.index]
    assert located.declaration is not None and located.amounts[event.ordinal] == 0.
    assert located.pressure == pytest.approx(439950., abs=1.)
    assert located.declaration.pressure.free and located.declaration.pressure.value == located.pressure
    eq.compile_problem(model, located.declaration)
    replay = eq.solve_equilibrium(model, located.declaration, start=located)
    assert replay.success and replay.pressure == pytest.approx(located.pressure, rel=1e-10, abs=1e-12)
    assert eq.derivative(model, replay, "Pressure", "temperature_k").action is not None
    liquid = located.declaration.phases[event.ordinal]
    assert liquid.kind == eq.PhaseKind.Liquid and liquid.amount.kind == _core.AmountKind.Pinned
    if policy == eq.EventPolicy.Cross:
        assert event.status == eq.EventStatus.Crossed and event.restart is not None and path.success
        assert path.states[-1].pressure == pytest.approx(1e6, rel=1e-10)
    else:
        assert event.status == eq.EventStatus.Located and event.restart is None
        assert located.pressure is not None and path.states[-1].pressure is not None
        assert path.states[-1].pressure <= located.pressure < 1e6
    for state in path.states:
        assert state.declaration is not None
        for phase, amount in zip(state.declaration.phases, state.amounts, strict=True):
            assert phase.amount.kind == (_core.AmountKind.Free if amount > 0 else _core.AmountKind.Pinned)


@pytest.mark.parametrize(("start", "end", "transition"), [
    (5., 7.5, eq.Transition.SolidAppears), (7.5, 5., eq.Transition.SolidExhausts),
])
def test_halite_pins_follow_each_state(start: float, end: float, transition: eq.Transition) -> None:
    options = arc("lever:0")
    options.event_policy = eq.EventPolicy.Cross
    with pytest.warns(DomainWarning, match="pressure"):
        path = eq.continue_equilibrium(held(), halite_in_water(start), halite_in_water(end), options)
    assert path.success
    event, = path.events
    assert event.transition == transition and event.status == eq.EventStatus.Crossed
    before, after = (side.declaration.solids[0].amount.kind for side in (event.before, event.after))
    expected = (_core.AmountKind.Pinned, _core.AmountKind.Free)
    assert (before, after) == (expected if start < end else expected[::-1])
    assert (path.states[0].solid_amounts[0] > 0) == (start > end)
    assert (path.states[-1].solid_amounts[0] > 0) == (end > start)
    for state in path.states:
        assert state.declaration is not None
        solid, = state.declaration.solids
        if state.solid_amounts[0] > 0:
            assert solid.amount.kind == _core.AmountKind.Free
        else:
            assert solid.amount.kind == _core.AmountKind.Pinned and solid.amount.fraction == 0.
