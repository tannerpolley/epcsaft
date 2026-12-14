"""Halite at 298–308.15 K on the Clarke–Glew dissolution and JANAF solid standards (#355)."""
from __future__ import annotations

from dataclasses import replace
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import log
from typing import Any

import numpy as np
import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R
from epcsaft import IdealInterval, Mixture, ParameterError, Parameters, Pure, ThermochemistryRecord, equilibrium as eq
from epcsaft.eos import property_asl_record
from tests.eos.test_asl_property_record import halite as property_halite
from tests.equilibrium.test_asl_equilibrium_record import (
    H_MATRIX, H_Q0, OPTIONS, callback_row, check_equilibrium_row, check_outlet, fgh, halite_problem, native, raw,
)
from tests.native_inputs import (
    HALITE_LAW, HALITE_P as P, HALITE_PARAMETERS, HALITE_T as T, WATER_MOLAR_MASS,
    halite_calorics, halite_in_water, halite_water_record, held, same,
)
from tests.packets import parameters_json

HALITE_CALORICS = halite_calorics()
Kind, Status = eq.SolvedStateObservableKind, eq.SolvedStateActionStatus
H, SI, SOLID = [eq.SolvedStateObservable(kind) for kind in (Kind.SystemEnthalpy, Kind.SolidSaturationIndex, Kind.SolidAmount)]
SALT = eq.SolvedStateActionDirection(0.0, 0.0, [0.0, 1.0, 1.0], [])
THERMAL = eq.SolvedStateActionDirection(1.0, 0.0, [0.0] * 3, [])
SOLID_H = {(T, P): -411120.6768, (T, 1e6): -411096.3227,
           (303.15, P): -410867.8856, (303.15, 1e6): -410843.5315}


@cache
def model() -> Mixture:
    return held(thermochemistry=halite_water_record())


def brine(m: float, precipitate: bool, t: float = T, p: float = P) -> eq.Problem:
    return halite_in_water(m, eq.Free() if precipitate else eq.Pinned(0.0), t, p, calorics=HALITE_CALORICS)


def solve(mixture: Mixture, target: eq.Problem) -> eq.EquilibriumResult:
    state = eq.solve_equilibrium(mixture, target)
    assert state.success, state.message
    return state


def actions(mixture: Mixture, target: eq.Problem, state: eq.EquilibriumResult,
            observables: list[Any], *directions: Any) -> list[Any]:
    zero = eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * 3, [0.0] * len(mixture.active_parameter_values))
    request = eq.SolvedStateActionRequest(observables, list(directions) or [zero])
    return eq.solved_state_actions(eq.compile_problem(mixture, target), state, request).results


def read(item: Any, action: bool = False) -> float:
    value = item.action if action else item.value
    assert item.status == Status.Available and value is not None, (item.status, item.diagnostic_message)
    return float(value)


def test_halite_shomate_at_source_pressure(evidence: Any) -> None:
    """G1. Isolate the record evaluator from the dissolution law and the fluid EOS terms."""
    record = ThermochemistryRecord(1e5, [HALITE_CALORICS])
    parameters = Parameters.from_json(parameters_json("hda-pc-saft", 1), components=["toluene"])
    evaluator = Pure(parameters, thermochemistry=record)
    for t, expected in ((298.15, (50.501247, -0.412718, 72.109299)),
                        (300.0, (50.543605, 93.053842, 72.421819)),
                        (308.15, (50.724861, 505.728587, 73.779037)),
                        (350.0, (51.548249, 2646.333884, 80.291631))):
        state = evaluator.state(t, rho=1e5 / (R * t))
        assert state.ideal_enthalpy is not None
        actual = (state.ideal_isobaric_heat_capacity, state.ideal_enthalpy + 411120.3, state.ideal_entropy)
        for quantity, value, reference in zip(("cp", "h_increment", "s"), actual, expected, strict=True):
            same(evidence, f"G1/{quantity}", value, reference, atol=1e-6, rtol=0.0, T_K=t, P_Pa=1e5)


def test_system_properties_with_halite() -> None:
    target = brine(7.0, True)
    mixture = model()
    state = solve(mixture, target)
    compiled = eq.compile_problem(mixture, target)
    # Adding salt at saturation produces one mole of solid at unchanged fluid state.
    volume = target.solids[0].molar_volume_m3_per_mol
    for kind, solid_value, rounding in (
        (Kind.SystemEntropy, 72.109299, 0.5e-6),
        (Kind.SystemInternalEnergy, SOLID_H[T, P] - P * volume, 0.005),
        (Kind.SystemVolume, volume, 0.0),
    ):
        item, = actions(mixture, target, state, [eq.SolvedStateObservable(kind)], SALT)
        assert read(item, action=True) == pytest.approx(solid_value, rel=1e-10, abs=rounding)
        assert state.system_property(compiled, kind).value == pytest.approx(read(item), rel=1e-10, abs=0.0)
        with pytest.raises(ValueError, match="Mole basis counts fluid phases"):
            state.system_property(compiled, kind, molar=True)


@pytest.mark.parametrize(("t", "p"), SOLID_H)
def test_saturated_salt_enthalpy_action(evidence: Any, t: float, p: float) -> None:
    """G2. Added salt at fixed T, P and water inventory only increases solid amount."""
    target = brine(7.0, True, t, p)
    state = solve(model(), target)
    assert state.solid_amounts[0] > 0.0
    item, = actions(model(), target, state, [H], SALT)
    same(evidence, "G2/h_s", read(item, action=True), SOLID_H[t, p], atol=0.005, rtol=0.0, T_K=t, P_Pa=p)


@pytest.mark.parametrize(("t", "p"), SOLID_H)
@pytest.mark.parametrize("m", [
    pytest.param(0.1, marks=pytest.mark.release),
    pytest.param(1.0, marks=pytest.mark.release),
    3.0,
    pytest.param(6.0, marks=pytest.mark.release),
])
def test_dissolution_enthalpy_from_saturation_index(evidence: Any, t: float, p: float, m: float) -> None:
    """G3. Gibbs–Helmholtz on the neutral salt pair with halite pinned to zero."""
    target = brine(m, False, t, p)
    state = solve(model(), target)
    dH, = actions(model(), target, state, [H], SALT)
    dSI, = actions(model(), target, state, [SI], THERMAL)
    q = read(dH, action=True) - SOLID_H[t, p]
    expected = -R * t**2 * log(10.0) * read(dSI, action=True)
    same(evidence, "G3/q", q, expected, atol=0.005, rtol=0.0, T_K=t, P_Pa=p, m_mol_per_kg=m)


def test_precipitation_enthalpy_integrates_saturation_index(evidence: Any) -> None:
    """G4. Verify the same-feed energy difference with saturation-index values alone."""
    saturated, homogeneous = brine(7.0, True), brine(7.0, False)
    stable, metastable = (solve(model(), target) for target in (saturated, homogeneous))
    solid = stable.solid_amounts[0]
    msat = 7.0 - solid
    enthalpy = [read(actions(model(), target, state, [H])[0])
                for target, state in ((saturated, stable), (homogeneous, metastable))]
    balance = enthalpy[0] - enthalpy[1]
    independent = {}
    for count in (4, 8):
        nodes, weights = np.polynomial.legendre.leggauss(count)
        for step in (0.02, 0.01):
            derivative = []
            for node in nodes:
                m = msat + solid / 2 * (1.0 + node)
                plus, minus = [solve(model(), halite_in_water(m, eq.Pinned(0.0), T + sign * step)).solid_affinity_decades[0]
                               for sign in (1, -1)]
                derivative.append((plus - minus) / (2 * step))
            independent[count, step] = R * T**2 * log(10.0) * solid / 2 * float(weights @ derivative)
    evidence.observe("G4/streams", saturated_J=enthalpy[0], homogeneous_J=enthalpy[1], m_sat=msat, solid_mol=solid)
    for (count, step), value in independent.items():
        same(evidence, "G4/energy", balance, value, atol=0.01, rtol=0.0, nodes=count, step_K=step)
    same(evidence, "G4/temperature_refinement", independent[8, 0.02], independent[8, 0.01], atol=0.01, rtol=0.0)
    same(evidence, "G4/quadrature_refinement", independent[4, 0.01], independent[8, 0.01], atol=0.01, rtol=0.0)


Q = np.array([T, P, 1.0 / WATER_MOLAR_MASS, 7.0, *(v for _, _, v in HALITE_PARAMETERS)])
DIRECTIONS = [eq.SolvedStateActionDirection(d[0], d[1], [d[2], d[3], d[3]], d[4:].tolist()) for d in np.eye(7)]
ZERO = eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * 3, [0.0] * 3)
STEPS = (1e-3, 1e3, 1e-5, 1e-5, *(1e-5 * max(1.0, abs(t)) for t in Q[4:]))


def problem_at(q: np.ndarray, precipitate: bool) -> eq.Problem:
    target = halite_problem(q, eq.Free() if precipitate else eq.Pinned(0.0))
    target.solids = [replace(target.solids[0], calorics=HALITE_CALORICS)]
    return target


def active_model(q: np.ndarray) -> Mixture:
    shifts = {name: float(v) - base for (name, _, base), v in zip(HALITE_PARAMETERS, q[4:], strict=True)}
    return held(shifts, tuple(item for _, item, _ in HALITE_PARAMETERS), halite_water_record())


def derivative(evidence: Any, order: int, indices: tuple[int, ...], exact: float, plus: float, minus: float,
               h: float, precipitate: bool) -> bool:
    difference = (plus - minus) / (2 * h)
    limit = (1e-6 if order == 1 else 1e-5) * abs(exact) + 10 * np.finfo(float).eps * (abs(plus) + abs(minus)) / (2 * h)
    evidence.compare("G5/central_difference", exact, difference, order=order, columns=indices, step=h,
                     precipitate=precipitate, limit=limit)
    return bool(abs(difference - exact) <= limit)


@pytest.mark.parametrize("precipitate", (True, False))
def test_halite_enthalpy_action_columns(evidence: Any, precipitate: bool) -> None:
    """G5. Exact actions through second order, and third order on the two feed columns."""
    q = Q.copy()
    q[3] = 7.0 if precipitate else 3.0

    def evaluator(point: np.ndarray) -> Any:
        mixture, target = active_model(point), problem_at(point, precipitate)
        state = solve(mixture, target)
        compiled = eq.compile_problem(mixture, target)

        @cache
        def evaluate(indices: tuple[int, ...]) -> float:
            request = eq.SolvedStateActionRequest([H], [DIRECTIONS[i] for i in indices] or [ZERO])
            item, = eq.solved_state_actions(compiled, state, request).results
            return read(item, action=bool(indices))
        return evaluate

    center = evaluator(q)
    columns: list[tuple[int, ...]] = [(i,) for i in range(7)]
    columns.extend(combinations_with_replacement(range(7), 2))
    columns += list(combinations_with_replacement((2, 3), 3))
    failed: list[tuple[int, ...]] = []
    for j, step in enumerate(STEPS):
        selected = [indices for indices in columns if indices[-1] == j]
        matched = {indices: False for indices in selected}
        for scale in (4.0, 1.0, 0.25):
            h = step * scale
            plus, minus = (evaluator(q + sign * h * np.eye(7)[j]) for sign in (1, -1))
            for indices in selected:
                low = indices[:-1]
                passes = derivative(evidence, len(indices), indices, center(indices), plus(low), minus(low), h, precipitate)
                matched[indices] |= passes
        failed.extend(indices for indices in selected if not matched[indices])
    assert not failed, failed


def test_halite_enthalpy_callback_matches_engine(evidence: Any) -> None:
    """G5, ASL. A regenerated v9 record retains all solved H outputs."""
    mixture = active_model(Q)
    text = eq.asl_record(mixture, problem_at(Q, True), OPTIONS, [0.0] * 3, H_MATRIX, list(Q[2:4]), 0, 0.0)
    star = Q + np.array([0.2, 5000.0, 0.02, 0.01, 0.01, 0.001, 0.001])
    for q in (Q, star):
        expected, = native(active_model(q), q[2:4], problem_at(q, True), enthalpy=True, matrix=H_MATRIX)
        values = [fgh(text, q, None, order, 3, 1)[0] for order in (0, 1)]
        got = callback_row(text, q, None, 3, 1)
        evidence.compare("G5/callback", got, expected, q=q.tolist())
        assert values == [got[0]] * 2
        check_equilibrium_row(got, expected, q)


def test_halite_outlet_callbacks() -> None:
    q = Q.copy()
    q[1] = 1e6
    mixture, target = active_model(q), problem_at(q, True)
    text = eq.asl_record(mixture, target, OPTIONS, [0.0] * 3, H_MATRIX, list(q[2:4]), 0, 0.0)
    reads = [eq.SolvedStateObservable(kind, 0) for kind in (Kind.PhaseEnthalpy, Kind.SolidEnthalpy, Kind.SolidSaturationIndex)]
    rows = native(mixture, q[2:4], target, matrix=H_MATRIX, reads=reads)
    for name, expected in zip(("phase_enthalpy", "solid_enthalpy", "solid_saturation_index"), rows, strict=True):
        check_outlet(text, q, name, 0, expected)


def test_unavailable_solid_outlet_keeps_independent_asl_rows() -> None:
    # Manufactured independent anchors for all three species isolate the missing solid record.
    water = halite_water_record()
    mixture = held(thermochemistry=ThermochemistryRecord(water.standard_pressure, [water.component_intervals[0]] * 3))
    q = Q[:4]
    target = halite_problem(q)
    text = eq.asl_record(mixture, target, OPTIONS, [0.0] * 3, H_MATRIX, list(q[2:]), 0, 0.0)
    reads = [eq.SolvedStateObservable(kind, 0) for kind in (Kind.PhaseEnthalpy, Kind.SolidSaturationIndex, Kind.SolidAmount)]
    rows = native(mixture, q[2:], target, matrix=H_MATRIX, reads=reads)
    for suffix, order in (("_value", 0), ("_first_order", 1), ("", 2)):
        with pytest.raises(RuntimeError, match="missing_thermochemistry:solid"):
            raw("epcsaft_equilibrium_solid_enthalpy" + suffix, [*q, text, "0"], order)
        with pytest.raises(RuntimeError, match="missing_thermochemistry:system"):
            raw("epcsaft_equilibrium_system_enthalpy" + suffix, [*q, text], order)
    for name, expected in zip(("phase_enthalpy", "solid_saturation_index", "solid_amount"), rows, strict=True):
        check_outlet(text, q, name, 0, expected)


def test_solid_outlet_pressure_and_entering_limit(evidence: Any) -> None:
    target = brine(7.0, True, p=1e6)
    state = solve(model(), target)
    pressure = eq.SolvedStateActionDirection(0., 1., [0.] * 3, [])
    energy = eq.SolvedStateObservable(Kind.SolidEnthalpy, 0)
    mixed, = actions(model(), target, state, [energy], SALT, pressure)
    volume = target.solids[0].molar_volume_m3_per_mol
    same(evidence, "outlet/d2H_dsalt_dP", read(mixed, True), volume, rtol=1e-10, atol=1e-12 * volume)
    molar = read(eq.derivative(model(), state, ("SolidEnthalpy", "halite"), SALT), True)
    same(evidence, "outlet/solid-H", read(mixed), state.solid_amounts[0] * molar, rtol=1e-10, atol=0.)
    saturation = 7.0 - state.solid_amounts[0]
    center = solve(model(), brine(saturation, False, p=1e6))
    water = eq.BoundaryPath(eq.SolvedStateActionDirection(0., 0., [1. / WATER_MOLAR_MASS, 0., 0.], []))
    event = eq.BoundaryEvent(eq.BoundaryKind.SolidExhausted, "halite", center, water, status=eq.BoundaryStatus.Located,
                             locator=eq.BoundaryControls(0., 0., [0., 1., 1.]))
    result = eq.boundary_actions(model(), event, [SOLID, energy]).event
    assert result.status == eq.BoundaryStatus.Transverse, result.cause
    assert result.before.actions and result.after.actions
    amount, entering = result.before.actions.results
    assert read(entering) == 0. and read(amount, True) != 0.
    same(evidence, "outlet/entering-H", read(entering, True), molar * read(amount, True), rtol=1e-10, atol=0.)
    assert read(result.after.actions.results[1], True) == 0.


@pytest.mark.parametrize("outside", [False, True])
def test_unusable_candidate_calorics(outside: bool) -> None:
    # A less stable polymorph is strictly absent. Halite alone completes the aqueous salt anchor.
    target = brine(7.0, True)
    law = eq.ReactionLogPolynomial(HALITE_LAW.a + 0.1, HALITE_LAW.b, HALITE_LAW.c, HALITE_LAW.d,
                                   T, HALITE_LAW.temperature_min, HALITE_LAW.temperature_max, HALITE_LAW.standard_state_id)
    interval = HALITE_CALORICS[0]
    excluded = [IdealInterval(T + 1., interval.upper, True, True, interval.correlation)] if outside else []
    target.solids = [target.solids[0], replace(target.solids[0], name="other", correlation=law, calorics=excluded)]
    state = solve(model(), target)
    assert state.solid_amounts[0] > 0. and state.solid_amounts[1] == 0. and state.solid_affinity_decades[1] < 0.
    fluid = eq.SolvedStateObservable(Kind.PhaseEnthalpy, 0)
    crystal, absent = [eq.SolvedStateObservable(Kind.SolidEnthalpy, i) for i in range(2)]
    for ds in ([SALT], [SALT, THERMAL]):
        total, liquid, present, zero = actions(model(), target, state, [H, fluid, crystal, absent], *ds)
        for action in (False, True):
            assert read(zero, action) == 0.
            a, b, h = (read(x, action) for x in (liquid, present, total))
            scale = max(abs(a), abs(b), abs(h))
            assert np.isfinite([a, b, h]).all() and abs(a+b-h) <= max(1e-12 * scale, 1e-10 * scale)
    # Reverse the availability: the inactive record is now indispensable for the fluid alone.
    target.solids = [replace(target.solids[0], calorics=excluded), replace(target.solids[1], calorics=HALITE_CALORICS)]
    state = solve(model(), target)
    total, liquid, present, zero, amount, index = actions(model(), target, state, [H, fluid, crystal, absent, SOLID, SI], SALT)
    assert total.status == present.status == (Status.OutsideInterval if outside else Status.MissingThermochemistry)
    assert liquid.status == amount.status == index.status == Status.Available and read(zero, True) == 0.


def test_inactive_caloric_anchor_prefers_interior() -> None:
    target = brine(5., True)
    wide = target.solids[0]
    interval = HALITE_CALORICS[0]
    edge = replace(wide, name="edge", calorics=[IdealInterval(T, interval.upper, True, True, interval.correlation)])
    fluid = eq.SolvedStateObservable(Kind.PhaseEnthalpy, 0)
    reference, = actions(model(), target, solve(model(), target), [fluid], THERMAL)
    assert read(reference, True) == pytest.approx(3180.206, abs=0.0005, rel=0.)
    for order in ([edge, wide], [wide, edge]):
        target.solids = order
        result, = actions(model(), target, solve(model(), target), [fluid], THERMAL)
        for derivative in (False, True):
            assert read(result, derivative) == pytest.approx(read(reference, derivative), rel=1e-10, abs=0.)


def test_solid_enthalpy_refusals_and_amounts(evidence: Any) -> None:
    """G6. The row consistency rule and caloric admission leave the equilibrium amounts available."""
    target = brine(7.0, True)
    state = solve(model(), target)
    baseline = actions(model(), target, state, [H, SOLID], SALT)
    bare = halite_in_water(7.0)
    missing, solid = actions(model(), bare, solve(model(), bare), [H, SOLID], SALT)
    assert (missing.status, missing.value, missing.action) == (Status.MissingThermochemistry, None, None)
    assert (solid.value.hex(), solid.action.hex()) == (baseline[1].value.hex(), baseline[1].action.hex())
    cold = brine(7.0, True, 295.0)
    outside, = actions(model(), cold, solve(model(), cold), [H])
    assert outside.status == Status.OutsideInterval and "halite" in outside.diagnostic_message
    copy = replace(target.solids[0], name="halite copy", amount=eq.Pinned(0.0))
    target.solids = [target.solids[0], copy]
    repeated, = actions(model(), target, solve(model(), target), [H])
    assert read(repeated) == baseline[0].value
    shifted = eq.ReactionLogPolynomial(HALITE_LAW.a + 0.01, HALITE_LAW.b, HALITE_LAW.c, HALITE_LAW.d,
                                      T, HALITE_LAW.temperature_min, HALITE_LAW.temperature_max, HALITE_LAW.standard_state_id)
    target.solids = [target.solids[0], replace(copy, correlation=shifted)]
    inconsistent, = actions(model(), target, solve(model(), target), [H])
    assert inconsistent.status == Status.ReferenceUnavailable
    assert "supplied records inconsistent with solid" in inconsistent.diagnostic_message
    assert "residual" in inconsistent.diagnostic_message and "criterion" in inconsistent.diagnostic_message
    evidence.observe("G6/inconsistent", cause=inconsistent.diagnostic_message)

    target = brine(7.0, True)
    law_direction = eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * 3, [])
    law_direction.solid_log_k = [1.0]
    outlets = [eq.SolvedStateObservable(kind, 0) for kind in (Kind.PhaseEnthalpy, Kind.SolidEnthalpy)]
    enthalpy, liquid, crystal, solid = actions(model(), target, state, [H, *outlets, SOLID], law_direction)
    for item in (enthalpy, liquid, crystal):
        assert item.status == Status.ReferenceUnavailable and "carries no temperature slope" in item.diagnostic_message
        assert item.value is not None and item.action is None
    assert enthalpy.value == baseline[0].value
    assert read(solid, action=True) < 0.0

    mixture = active_model(Q)
    with pytest.raises(ParameterError, match="invalid ASL affine feed/phase contract"):
        eq.asl_record(mixture, problem_at(Q, False), OPTIONS, [0.0] * 3, H_MATRIX, list(Q[2:4]), 0, 0.0)
    text = eq.asl_record(mixture, problem_at(Q, True), OPTIONS, [0.0] * 3, H_MATRIX, list(Q[2:4]), 0, 0.0)
    with pytest.raises(RuntimeError, match=r"phase_boundary_not_differentiable:system.enthalpy: solid halite is absent"):
        fgh(text, [*Q[:3], 6.0, *Q[4:]], None, 1, 3, 1)


@pytest.mark.release
def test_halite_calorics_archive(evidence: Any) -> None:
    """G7. Equilibrium v8 is refused and property v5 serializes neither caloric interval variant."""
    mixture, former, bare, reference = property_halite()
    data = former.encode()
    fingerprint = sha256(data).hexdigest()
    evidence.observe("G7/property_archive", bytes=len(data), sha256=fingerprint)
    assert len(data) == 4148
    assert fingerprint == "f1240c2ff479eb8ecf0cadecb2b9a7891946e4ed82588b87447ab33e3d3d4151"
    assert property_asl_record(mixture, solids=[replace(bare, calorics=HALITE_CALORICS)._native(mixture)],
                               neutral_reference=reference._native(mixture)) == former
    active = active_model(Q)
    text = eq.asl_record(active, problem_at(Q, True), OPTIONS, [0.0] * 3, H_MATRIX, list(Q[2:4]), 0, 0.0)
    assert "epcsaft.asl.equilibrium.v9" in text
    with pytest.raises(RuntimeError, match="epcsaft_equilibrium:.*equilibrium.v9"):
        fgh(text.replace("equilibrium.v9", "equilibrium.v8"), H_Q0, None, 0, 3, 1)


def test_candidate_salt_outlet_enthalpies(evidence: Any) -> None:
    """Close v10 outlet energies through order two on either side of sylvite appearance."""
    from epcsaft import IdealCorrelation, IdealShomate, ThermochemistryPacket
    from tests.equilibrium.test_halite_sylvite import INVARIANT_FEED, SYLVITE_LAW, TERNARY, liquid_molalities, problem
    from tests.packets import PACKETS

    nasa = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-ideal-gas/1/parameters/nasa9-records.json").select(["water"])
    thermal = ThermochemistryRecord(nasa.standard_pressure, [nasa.component_intervals[0], [], [], []])
    params = Parameters.from_json(parameters_json("held-2014-strategy2", 2), components=list(TERNARY))
    mixture = Mixture(params, thermochemistry=thermal)
    # NIST-JANAF (Chase 1998), KCl(cr), 298–900 K, 1 bar. Formation enthalpy in J/mol.
    kcl = IdealShomate([35.41597, 70.03472, -91.38233, 52.52426, 0.153460, -449.1357, 108.9982, -436.6841], -436684.1)
    correlation = IdealCorrelation(kcl, 1e5)
    sylvite = [IdealInterval(298., 900., True, True, correlation)]
    water = 1. / WATER_MOLAR_MASS
    na, k = INVARIANT_FEED
    matrix = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 1., 1.]]
    target = problem(T, na, k)
    target.phases = [eq.Phase("L", kind="liquid", support=TERNARY)]
    target.feed = eq.Amounts(dict(zip(TERNARY, (water, na, k, na+k), strict=True)))
    halite, salt = target.solids
    target.solids = [replace(halite, calorics=HALITE_CALORICS), replace(salt, calorics=sylvite)]
    _, _, onset, _ = liquid_molalities(solve(mixture, target))

    def record() -> str:
        return eq.asl_record(mixture, target, OPTIONS, [0.] * 4, matrix, [water, na, k], 0, 0., candidate_solids=True)

    def check(text: str, feed: float, label: str) -> None:
        q = (T, P, water, na, feed)

        def row(name: str, index: int) -> np.ndarray:
            v, g, h = raw("epcsaft_equilibrium_" + name, [*q, text, str(index)], 2)
            n = len(q)
            return np.array([v, *g[:n], *h[:n * (n + 1) // 2]])

        liquid = row("phase_enthalpy", 0)
        crystal = row("solid_enthalpy", 0)
        potassium = row("solid_enthalpy", 1)
        amount = row("solid_amount", 1)
        si = row("solid_saturation_index", 1)
        assert row("solid_amount", 0)[0] > 0. and crystal[0] < 0. and liquid[0] < 0.
        assert np.isfinite(si).all()
        if feed < onset:
            assert (amount == 0.).all() and (potassium == 0.).all()
            assert si[0] < 0. and si[5] > 0. and si[-1] != 0.
        else:
            assert amount[0] > 0. and potassium[0] < 0. and abs(si[0]) < 1e-10
        system = np.array(callback_row(text, q, None, 4, 1))
        # Scale each entry in J per corresponding coordinate product by its largest summand or total.
        scale = np.max(np.abs([liquid, crystal, potassium, system]), axis=0)
        residual = np.abs(liquid + crystal + potassium - system)
        evidence.observe("outlet/" + label, kcl_mol=feed, solid_mol=amount[0], si_decades=si[0],
                         si_gradient=si[5], si_curvature=si[-1], system_J=system[0],
                         value_error_J=residual[0], gradient_errors=residual[1:6].tolist(), hessian_errors=residual[6:].tolist())
        assert np.isfinite(scale).all() and np.all(residual <= np.maximum(1e-12 * scale, 1e-10 * scale))

    text = record()
    check(text, 1., "absent")
    check(text, k, "present")
    low = replace(target, feed=eq.Amounts(dict(zip(TERNARY, (water, na, 1., na+1.), strict=True))))
    index_read = eq.SolvedStateObservable(Kind.SolidSaturationIndex, 1)
    expected, = native(mixture, [water, na, 1.], low, matrix=matrix, reads=[index_read])
    check_outlet(text, (T, P, water, na, 1.), "solid_saturation_index", 1, expected)
    for name, index in (("solid_enthalpy", 1), ("solid_saturation_index", 1), ("phase_enthalpy", 0)):
        args = [T, P, water, na, onset, text, str(index)]
        symbol = "epcsaft_equilibrium_" + name
        assert np.isfinite(raw(symbol + "_value", args, 0)[0])
        for suffix, order in (("_first_order", 1), ("", 2)):
            with pytest.raises(RuntimeError, match="phase_boundary_not_differentiable"):
                raw(symbol + suffix, args, order)

    # The fluid loses its neutral KCl(aq) anchor. Inactive solid energy remains exactly zero.
    target.solids = [target.solids[0], salt]
    unanchored = record()
    crystal_read = eq.SolvedStateObservable(Kind.SolidEnthalpy, 0)
    crystal, = native(mixture, [water, na, 1.], low, matrix=matrix, reads=[crystal_read])
    assert crystal[0] == pytest.approx(-793525.45, abs=0.005, rel=0.)
    check_outlet(unanchored, (T, P, water, na, 1.), "solid_enthalpy", 0, crystal)
    for name, selector in (("phase", ["0"]), ("system", [])):
        with pytest.raises(RuntimeError, match="reference_unavailable.*undetermined neutral calorics"):
            raw(f"epcsaft_equilibrium_{name}_enthalpy", [T, P, water, na, 1., unanchored, *selector], 2)
    check_outlet(unanchored, (T, P, water, na, 1.), "solid_enthalpy", 1, [0.] * 21)

    # A manufactured less stable copy supplies the missing row independently.
    # A constant ln K shift leaves its enthalpy unchanged.
    law = SYLVITE_LAW
    shifted = eq.ReactionLogPolynomial(law.a + 0.1, law.b, law.c, law.d, law.reference_temperature,
                                       law.temperature_min, law.temperature_max, law.standard_state_id, law.e, law.f)
    anchor = replace(salt, name="KCl-anchor", correlation=shifted, calorics=sylvite)
    for label, intervals in (("missing", []), ("outside", [IdealInterval(300., 900., True, True, correlation)])):
        target.solids = [target.solids[0], replace(salt, calorics=intervals), anchor]
        check(record(), 1., label)
