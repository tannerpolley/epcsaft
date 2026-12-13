"""Installed-wheel transport of EqID: equilibrium_isobaric_heat_capacity."""
import pytest
from epcsaft import Mixture, ActiveParameter, ParameterFamily, PropertyObservable, regression
from epcsaft.equilibrium import Amounts, Phase, Problem, Reaction, SolvedStateObservable, SolvedStateObservableKind as Kind
from epcsaft.equilibrium import SolvedStateActionRequest, SolvedStateActionDirection, SolvedStateActionResult
from epcsaft.equilibrium import compile_problem, solve_equilibrium, solved_state_actions, SolvedStateActionStatus
from tests.native_inputs import A_RECORD, ETHANE, dimer_problem, parameters, records, twin_ethane


@pytest.mark.parametrize("reference_pressure", [None, 5.0e6])
def test_apparent_heat_capacity_transport(reference_pressure: float | None) -> None:
    parameters = twin_ethane(A_RECORD, []).parameters
    model = Mixture(parameters, active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])],
                    thermochemistry=records(A_RECORD, []))
    problem = dimer_problem(260.0, reference_pressure)
    observation = regression.observation(parameters, "equilibrium_isobaric_heat_capacity", problem,
                                        observed=1.0, form="difference", scale=1.0, mass_basis=False)
    prediction = regression.predict(model, observation)
    direction = SolvedStateActionDirection(0.0, 0.0, [0.0, 0.0], [1.0])
    state = solve_equilibrium(model, problem)
    action = solved_state_actions(compile_problem(model, problem), state, SolvedStateActionRequest(
        [SolvedStateObservable(Kind.EquilibriumIsobaricHeatCapacity)], [direction])).results[0]
    columns = regression.differentiate(model, observation)
    assert prediction.value is not None and action.value == prediction.value
    assert prediction.unit == action.unit == "J/(mol-feed K)"
    assert action.action is not None and columns.value[0] == action.action


@pytest.mark.parametrize("with_temperature", [False, True])
def test_incompatible_ph_direction_preserves_apparent_cp(with_temperature: bool, evidence: object) -> None:
    from tests.equilibrium.test_reference_calorics import _anchored_isomers, _TSYS
    from tests.native_inputs import same

    case, liquid = _anchored_isomers("PH")
    obs = [SolvedStateObservable(Kind.EquilibriumIsobaricHeatCapacity)]
    if with_temperature:
        obs.append(_TSYS)
    intercept = SolvedStateActionDirection(0, 0, [0, 0], [0], [[1, 0, 0, 0]])
    batch = solved_state_actions(case[1], case[2], SolvedStateActionRequest(obs, [intercept]))
    for item in batch.results:
        assert item.status == SolvedStateActionStatus.ReferenceUnavailable and item.action is None
        assert "source direction inconsistent with fixed record anchors" in (item.diagnostic_message or "")
    same(evidence, f"isomers/PH/Cp/with-temperature-{with_temperature}", batch.results[0].value,
         liquid.total_isobaric_heat_capacity, 1e-12, 1e-10)


@pytest.mark.parametrize("excluded", [False, True])
def test_apparent_heat_capacity_conserved_trace(excluded: bool) -> None:
    model = twin_ethane(A_RECORD, A_RECORD)
    problem = dimer_problem(260.0, None, feed={"s0": 2.0, "s1": 0.0})
    problem.reactions = ()
    if excluded:
        problem.phases = [Phase("L", kind="liquid", support=("s0",))]
    state = solve_equilibrium(model, problem)
    compiled = compile_problem(model, problem)
    observable = SolvedStateObservable(Kind.EquilibriumIsobaricHeatCapacity)
    inserted = solved_state_actions(compiled, state, SolvedStateActionRequest(
        [observable], [SolvedStateActionDirection(0.0, 0.0, [0.0, 1.0], [])])).results[0]
    regular = solved_state_actions(compiled, state, SolvedStateActionRequest(
        [observable], [SolvedStateActionDirection(0.0, 0.0, [0.0, 0.0], [])])).results[0]
    assert inserted.value is not None and inserted.value == regular.value
    if excluded:
        assert inserted.status == SolvedStateActionStatus.SupportChange and inserted.action is None
    else:
        # The two labels have identical EOS and caloric records, so Cp per mole is invariant.
        assert inserted.status == SolvedStateActionStatus.Available
        assert inserted.action == pytest.approx(0.0, abs=1e-12 * abs(inserted.value) / 2)


def test_conserved_trace_entropy_mixed_actions() -> None:
    model = twin_ethane(A_RECORD, A_RECORD)
    problem = dimer_problem(260.0, None, feed={"s0": 2.0, "s1": 0.0})
    problem.reactions = ()
    temperature = SolvedStateActionDirection(1.0, 0.0, [0.0, 0.0], [])
    trace = SolvedStateActionDirection(0.0, 0.0, [0.0, 1.0], [])
    host = SolvedStateActionDirection(0.0, 0.0, [1.0, 0.0], [])
    extensive = SolvedStateObservable(Kind.SystemEntropy)
    molar = SolvedStateObservable(Kind.PhaseProperty, property=PropertyObservable.TotalEntropy)

    def at(trace_mol: float, *directions: SolvedStateActionDirection) -> list[SolvedStateActionResult]:
        problem.feed = Amounts({"s0": 2.0, "s1": trace_mol})
        state = solve_equilibrium(model, problem)
        assert state.success
        return solved_state_actions(compile_problem(model, problem), state,
                                    SolvedStateActionRequest([extensive, molar], list(directions))).results

    # With identical labels, dS/dT is proportional to total moles. The difference gives the mixed action.
    face = at(0.0, temperature)[0].action
    interior = at(0.001, temperature)[0].action
    assert face is not None and interior is not None
    oracle = (interior - face) / 0.001
    assert oracle == pytest.approx(0.368348720419, rel=0.0, abs=1e-12)
    for pair in ((temperature, trace), (trace, temperature)):
        total, per_mole = at(0.0, *pair)
        assert total.status == per_mole.status == SolvedStateActionStatus.Available
        assert total.action == pytest.approx(oracle, rel=0.0, abs=1e-12)
        assert per_mole.action == pytest.approx(0.0, abs=1e-12)
    assert at(0.001, temperature, trace)[0].action == pytest.approx(oracle, rel=0.0, abs=1e-12)
    # Only R/N remains in the extensive mixed composition action after normalizing ideal mixing.
    total, per_mole = at(0.0, host, trace)
    assert total.action == pytest.approx(8.31446261815324 / 2, rel=0.0, abs=1e-12)
    assert per_mole.status == SolvedStateActionStatus.SupportChange and per_mole.action is None
    for row in at(0.0, trace, trace):
        assert row.status == SolvedStateActionStatus.SupportChange and row.action is None


@pytest.mark.parametrize("two_phases", [False, True], ids=["reacting-trace", "two-phase-trace"])
def test_unallocated_trace_feed_refused(two_phases: bool) -> None:
    pairs = [("k_ij", (i, j), 0.0) for i, j in ((0, 1), (0, 2), (1, 2))]
    liquid = Phase("L", kind="liquid")
    if two_phases:
        methane = (16.04, 1.0, 3.7039, 150.03)
        model = Mixture(parameters((methane, ETHANE, ETHANE), pairs))
        problem = Problem(T=250.0, P=3.75e6, feed=Amounts({"s0": 0.3, "s1": 0.7, "s2": 0.0}),
                          phases=[liquid, Phase("V", kind="vapor")])
    else:
        model = Mixture(parameters((ETHANE, ETHANE, ETHANE), pairs))
        problem = Problem(T=260.0, P=3.0e6, feed=Amounts({"s0": 2.0, "s1": 0.0, "s2": 0.0}), phases=[liquid],
                          reactions=[Reaction({"s1": -1.0, "s2": 1.0}, equilibrium_constant=1.0)])
    state = solve_equilibrium(model, problem)
    assert state.success and len(state.amounts) == (2 if two_phases else 1) and all(n > 0 for n in state.amounts)
    action = solved_state_actions(compile_problem(model, problem), state, SolvedStateActionRequest(
        [SolvedStateObservable(Kind.PhaseAmount)], [SolvedStateActionDirection(0.0, 0.0, [0.0, 0.0, 1.0], [])])).results[0]
    assert action.status == SolvedStateActionStatus.SupportChange and action.action is None


@pytest.mark.parametrize("fixed", [None, 3.0e6])
def test_anchored_equilibrium_and_frozen_capacities(fixed: float | None, evidence: object) -> None:
    from tests.equilibrium.test_reference_calorics import (
        CP, H, T0, _action, _checked, _dimer, _EPS, _HSYS, _PRESS, _TEMP, _TSYS, _XB,
    )
    from tests.native_inputs import same

    label = "fixed" if fixed else "system"
    tp = _dimer(fixed=fixed)
    feed = tp[1].feed_total
    apparent = SolvedStateObservable(Kind.EquilibriumIsobaricHeatCapacity)
    cv = SolvedStateObservable(Kind.PhaseProperty, 0, 0, PropertyObservable.TotalIsochoricHeatCapacity)
    volume = SolvedStateObservable(Kind.PhaseGibbsMolarVolume)
    tp_batch = _action(tp, [apparent, _HSYS, CP, cv], _TEMP)
    _, dh, _, _ = _checked(tp_batch)[0]
    cp_eq, h, cp_frozen, cv_frozen = _checked(tp_batch, values=True)[0]
    same(evidence, f"{label}/apparent/TP", cp_eq, dh / feed, 1e-12, 1e-10)
    ph = _dimer(fixed=fixed, target=("enthalpy_j", h))
    heat = SolvedStateActionDirection(0, 0, [0, 0], [0, 0], enthalpy_j=1.0)
    response = _action(ph, [apparent, _TSYS], heat)
    _, dt = _checked(response)[0]
    same(evidence, f"{label}/apparent/PH", response.results[0].value, 1 / (feed * dt), 1e-12, 1e-10)
    same(evidence, f"{label}/apparent/reciprocal", cp_eq, 1 / (feed * dt), 1e-12, 1e-10)
    with pytest.raises(ValueError, match="first actions only"):
        _action(tp, [apparent], _TEMP, _EPS)

    # Eliminate the composition tangent using a constant ln K increment. It changes neither
    # frozen h (its thermal derivative vanishes) nor v_G (no pressure dependence).
    intercept = SolvedStateActionDirection(0, 0, [0, 0], [0, 0], [[1, 0, 0, 0]])
    obs = [_XB, H, volume]
    xa, ha, va = _checked(_action(tp, obs, intercept))[0]
    xt, ht, vt = _checked(_action(tp, obs, _TEMP))[0]
    xp, _, vp = _checked(_action(tp, obs, _PRESS))[0]
    ht -= ha * xt / xa
    vt -= va * xt / xa
    vp = (vp - va * xp / xa) / _PRESS.pressure_pa
    assert vp < 0
    same(evidence, f"{label}/frozen/Cp", cp_frozen, ht, 1e-12, 1e-10)
    same(evidence, f"{label}/frozen/Cv", cv_frozen, ht + T0 * vt**2 / vp, 1e-12, 1e-10)
