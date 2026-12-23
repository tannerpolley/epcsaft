"""Closed flash replay on the #224 manufactured calorics and Gross (2001) fluids."""

from dataclasses import replace
from typing import Any

import numpy as np
import pytest

from epcsaft import (
    IdealCorrelation, IdealDIPPR107, IdealInterval, Mixture, ParameterError, Parameters, Pure,
    StatePoint, _core, equilibrium as eq,
)
from tests.equilibrium.test_solved_state_derivative import methane_ethane, propane
from tests.native_inputs import records

K = eq.SolvedStateObservableKind
D = eq.SolvedStateActionDirection
TOTALS = {"H": ("enthalpy_j", "enthalpy", K.SystemEnthalpy), "S": ("entropy_j_per_k", "entropy", K.SystemEntropy),
          "V": ("volume_m3", "volume", K.SystemVolume), "U": ("internal_energy_j", "internalEnergy", K.SystemInternalEnergy)}
CASES = {"liquid": (250., 1e6), "vapor": (350., 3e5), "supercritical": (420., 5e6),
         "binary": (180., 1e6), "pure-split": (300., 1e6)}
PAIRS = ("PV", "P-rho", "PU", "TH", "TS", "TU", "HS")


def thermal(binary: bool) -> Mixture:
    coefficients = [[25., 10., 500., 5., 1000.], [35., 20., 500., 10., 1000.]] if binary else [[45., 30., 500., 15., 1000.]]
    data = records(*[[IdealInterval(100., 550., True, True, IdealCorrelation(IdealDIPPR107(c, 298.15, 0., 0.), 1e5))]
                     for c in coefficients])
    if binary:
        return Mixture(methane_ethane("methane", "ethane").parameters, thermochemistry=data)
    return Pure(propane().parameters, thermochemistry=data)


def value(x: float | None) -> float:
    assert x is not None
    return x


def reference(case: str) -> tuple[Mixture, eq.Problem, Any, dict[str, float]]:
    model = thermal(case == "binary")
    t, p = CASES[case]
    phases = [eq.Phase("V", kind="vapor") if case == "vapor" else eq.Phase("L", kind="liquid")]
    split = case == "pure-split"
    if split or case == "binary":
        phases.append(eq.Phase("V", kind="vapor", amount=eq.Pinned(.3) if split else eq.Free()))
    feed = eq.Amounts(dict.fromkeys(model.component_ids, 1 / len(model.component_ids)))
    base = eq.Problem(T=t, P=eq.Free(p) if split else p, feed=feed, phases=phases, row_tolerance=1e-11)
    ref = eq.solve_equilibrium(model, base)
    assert ref.success, ref.message
    c = eq.compile_problem(model, base)
    totals = {key: value(ref.system_property(c, kind).value) for key, (_, _, kind) in TOTALS.items()}
    assert ref.pressure is not None
    assert totals["H"] == pytest.approx(totals["U"] + ref.pressure * totals["V"], rel=1e-10, abs=1e-12)
    return model, base, ref, totals


def cell(base: eq.Problem, ref: Any, totals: dict[str, float], pair: str) -> eq.Problem:
    targets: dict[str, Any] = {key: totals[k] for k, (key, _, _) in TOTALS.items() if k in pair}
    if pair == "P-rho":
        targets["volume_m3_per_mol"] = totals["V"]
    assert not isinstance(base.phases, eq.Discover)
    return replace(base, phases=[replace(p, amount=eq.Free()) for p in base.phases],
                   T=ref.temperature if "T" in pair else eq.Free(ref.temperature * 1.01),
                   P=ref.pressure if "P" in pair else eq.Free(ref.pressure * .99), **targets)


def check_state(r: Any, ref: Any) -> None:
    assert r.success, (r.message, r.discovery and r.discovery.failures)
    assert max(map(abs, r.classified_residuals)) <= 1e-10
    assert r.temperature == pytest.approx(ref.temperature, rel=1e-10, abs=1e-12)
    assert r.pressure == pytest.approx(ref.pressure, rel=1e-10, abs=1e-12)
    assert r.amounts == pytest.approx(ref.amounts, rel=1e-10, abs=1e-12)
    assert r.mole_fractions == pytest.approx(ref.mole_fractions, rel=1e-10, abs=1e-12)


def actions(c: Any, r: Any, kinds: list[Any], *directions: Any) -> list[float]:
    request = eq.SolvedStateActionRequest([eq.SolvedStateObservable(k) for k in kinds], list(directions))
    result = eq.solved_state_actions(c, r, request).results
    assert all(x.action is not None for x in result), [x.diagnostic_message for x in result]
    return [value(x.action) for x in result]


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("pair", PAIRS)
def test_s4_reciprocal(case: str, pair: str) -> None:
    model, base, ref, totals = reference(case)
    request = cell(base, ref, totals, pair)
    c = eq.compile_problem(model, request)
    solved = eq.solve_equilibrium(model, request)
    check_state(solved, ref)
    if case == "pure-split":  # Exchange of pure TP amounts has a null direction.
        return
    tp = eq.compile_problem(model, base)
    zeros = [0.] * len(model.component_ids)
    for dt, dp in ((ref.temperature, 0.), (0., ref.pressure)):
        delta = actions(tp, ref, [v[2] for v in TOTALS.values()], D(dt, dp, zeros, []))
        moves: dict[str, Any] = {TOTALS[key][0]: change for key, change in zip(TOTALS, delta, strict=True) if key in pair}
        if pair == "P-rho":
            moves["volume_m3_per_mol"] = delta[2] / tp.feed_total
        mapped = D(dt if "T" in pair else 0., dp if "P" in pair else 0., zeros, [], **moves)
        t, p = actions(c, solved, [K.Temperature, K.Pressure], mapped)
        assert abs(t - dt) <= 1e-6 * ref.temperature
        assert abs(p - dp) <= 1e-6 * ref.pressure


@pytest.mark.parametrize("case", ["liquid", "vapor", "supercritical", "binary"])
@pytest.mark.parametrize("pair", ["PH", "PS", "PU", "TH", "TS", "TU", "HS"])
def test_pressure_blocks(case: str, pair: str) -> None:
    """F4.5. Difference P gradients along solved coordinates and external T or P."""
    model, base, ref, totals = reference(case)
    request = cell(base, ref, totals, pair)
    c = eq.compile_problem(model, request)
    r = eq.solve_equilibrium(model, request)
    check_state(r, ref)
    y = np.array(r.coordinates)
    labels = c.coordinate_labels()
    n = len(y)
    # The last two directions are the fixed intensive controls.
    eye = np.eye(n + 2)
    p = labels.index("P / Pa") if isinstance(request.P, eq.Free) else n + 1
    t = labels.index("T / K") if isinstance(request.T, eq.Free) else n
    eye[p] *= r.pressure
    eye[t] *= r.temperature
    columns = [p, t]
    if p < n:
        columns.extend(i for i, key in enumerate(labels) if key.startswith(("ln x[", "ln eta[")))
        assert len(columns) == 2 + ref.phase_count*(1 + len(model.component_ids))

    # The inverse map must have zero second derivative when its targets
    # follow the exact TP surface. F4.5 uses TP and PP contractions.
    tp = eq.compile_problem(model, base)
    zeros = [0.] * len(model.component_ids)
    dt, dp = D(ref.temperature, 0., zeros, []), D(0., ref.pressure, zeros, [])
    targets = [v for key, v in TOTALS.items() if key in pair]

    def mapped(*directions: Any) -> Any:
        changes = actions(tp, ref, [kind for _, _, kind in targets], *directions)
        moves: dict[str, Any] = {target[0]: delta for target, delta in zip(targets, changes, strict=True)}
        return D(directions[0].temperature_k if t == n and len(directions) == 1 else 0.,
                 directions[0].pressure_pa if p == n+1 and len(directions) == 1 else 0., zeros, [], **moves)

    for first in (dt, dp):
        second = actions(c, r, [K.Temperature, K.Pressure], mapped(first), mapped(dp))
        correction = actions(c, r, [K.Temperature, K.Pressure], mapped(first, dp))
        assert abs(second[0] + correction[0]) <= 1e-6*ref.temperature
        assert abs(second[1] + correction[1]) <= 1e-6*ref.pressure

    def series(system: Any, point: Any, d: Any) -> Any:
        return np.asarray(system._row_series([point, d[:n], np.zeros(n)], [*d[n:], *([0.] * len(model.component_ids))]))

    def sample(d: Any) -> Any:
        ext = {}
        if t == n:
            ext["T"] = r.temperature + d[t]
        if p == n + 1:
            ext["P"] = r.pressure + d[p]
        chart = eq.compile_problem(model, replace(request, **ext)) if ext else c
        return series(chart, y + d[:n], eye[p])[:2]

    jac = np.array(c.jacobian(y.tolist())).reshape(-1, n)
    rp = series(c, y, eye[p])
    rows = [i for i, row in enumerate(c.rows) if row.kind in (_core.RowKind.Enthalpy, _core.RowKind.Entropy, _core.RowKind.InternalEnergy)]
    assert len(rows) == (2 if pair == "HS" else 1)
    for j in columns:
        d = eye[j]
        h = .00025  # #533 F4.5 two centered differences at fixed remaining coordinates
        grad, mixed = (8 * (sample(d*h/2) - sample(-d*h/2)) - (sample(d*h) - sample(-d*h))) / (6*h)
        rd = series(c, y, d)
        cross = series(c, y, d + eye[p])[2] - rp[2] - rd[2]
        for i in rows:
            if j in (p, t):
                assert rd[1, i] == pytest.approx(grad[i], rel=1e-6, abs=1e-6)
                if j < n:
                    assert jac[i] @ d[:n] == pytest.approx(grad[i], rel=1e-6, abs=1e-6)
            assert cross[i] == pytest.approx(mixed[i], rel=1e-6, abs=1e-6)
            if p < n and j < n:
                weights = np.eye(len(c.rows))[i]
                for operation in (c.hessian, c._constraint_hessian):
                    matrix = np.array(operation(y.tolist(), weights.tolist())).reshape(n, n)
                    assert eye[p, :n] @ matrix @ d[:n] == pytest.approx(mixed[i], rel=1e-6, abs=1e-6)


def checked(result: Any, ref: Any) -> None:
    check_state(result, ref)
    d = result.discovery
    assert d.completed and d.final_round is not None and d.declaration is not None
    report = d.rounds[d.final_round]
    assert report.completed and report.descent == "no_witness" and not report.undecided
    assert report.parent_coordinates == result.coordinates
    assert report.projection_failure is None
    assert len(d.declarations) == len(d.declaration_roles) == len(d.declaration_attempt_coordinates)
    if d.outer_points:
        initial = d.declarations[0].declaration
        assert not initial.temperature.free and not initial.pressure.free
        assert all(getattr(initial, key) is None for key, _, _ in TOTALS.values())


@pytest.mark.parametrize("pair", ["TP", "PH", "PS", "TV", "UV", *PAIRS])
def test_public_matrix(pair: str) -> None:
    model, base, ref, totals = reference("binary" if pair in ("TP", "PH", "PS", "TV", "UV") else "liquid")
    request = cell(base, ref, totals, pair)
    original = eq.solve_equilibrium(model, request)
    check_state(original, ref)
    targets: dict[str, Any] = {name: totals[k] for k, (name, _, _) in TOTALS.items() if k in pair}
    spec: dict[str, Any] = {alias: totals[k] for k, (_, alias, _) in TOTALS.items() if k in pair}
    if pair == "P-rho":
        spec["density"] = 1 / totals["V"]
        targets["volume_m3"] = totals["V"]
    for key, value in (("temperature", request.T), ("pressure", request.P)):
        if isinstance(value, eq.Free):
            spec[key + "_guess"] = value.guess
        else:
            spec[key] = value
    point = StatePoint(model, feed=base.feed)
    point.update(**spec)
    assert base.feed is not None
    for r in (point.result, eq.flash(model, feed=base.feed, T=request.T, P=request.P, **targets)):
        checked(r, original)
        assert r is not None and r.declaration is not None and r.discovery is not None
        assert r.declaration.temperature.free == isinstance(request.T, eq.Free)
        assert r.declaration.pressure.free == isinstance(request.P, eq.Free)
        assert eq.compile_problem(model, r.declaration).jacobian_rank == len(r.coordinates)


@pytest.mark.parametrize("quality", [0., .3, 1.])
@pytest.mark.parametrize("pair", ["Tx", "Px"])
def test_quality(pair: str, quality: float) -> None:
    model, base, ref, _ = reference("pure-split")
    phases = [eq.Phase("L", kind="liquid", amount=eq.Pinned(0.) if quality == 1 else eq.Free()),
              eq.Phase("V", kind="vapor", amount=eq.Free() if quality == 1 else eq.Pinned(quality))]
    t, p = (300., eq.Free(9e5)) if pair == "Tx" else (eq.Free(297.), ref.pressure)
    original = eq.solve_equilibrium(model, replace(base, phases=phases, T=t, P=p))
    spec = dict(temperature=300., pressure_guess=9e5) if pair == "Tx" else dict(pressure=ref.pressure, temperature_guess=297.)
    point = StatePoint(model, feed=base.feed, phaseFraction=quality, **spec)
    assert base.feed is not None
    for r in (point.result, eq.flash(model, feed=base.feed, T=t, P=p, phase_fraction=quality)):
        checked(r, original)
        assert r is not None and r.declaration is not None and r.discovery is not None
        assert r.discovery.termination == "constrained"
        assert eq.compile_problem(model, r.declaration).pinned_count == 1
    assert point.phase("V").phaseFraction == pytest.approx(quality, rel=1e-10, abs=1e-12)


@pytest.mark.parametrize("case", ["liquid", "vapor", "supercritical", "binary"])
def test_thermodynamic_actions(case: str) -> None:
    model, base, ref, total = reference(case)
    c = eq.compile_problem(model, base)
    t = ref.temperature
    zeros = [0.] * len(model.component_ids)
    dt, dp = D(1., 0., zeros, []), D(0., 1., zeros, [])
    h, s, v = K.SystemEnthalpy, K.SystemEntropy, K.SystemVolume
    ht, st, vt = actions(c, ref, [h, s, v], dt)
    hp, sp, vp = actions(c, ref, [h, s, v], dp)
    cp = value(eq.derivative(model, ref, "EquilibriumIsobaricHeatCapacity", dt).value) * c.feed_total
    for a, b in [(ht, cp), (st, cp/t), (sp, -vt), (hp-t*sp, total["V"]),
                 (ht*sp-hp*st, -cp*total["V"]/t)]:
        assert a == pytest.approx(b, rel=1e-10, abs=1e-12)
    if case != "binary":
        assert total["H"] - t*total["S"] == pytest.approx(
            model.state(t, rho=ref.molar_densities[0]).total_gibbs, rel=1e-10, abs=1e-12)
    tv = eq.solve_equilibrium(model, cell(base, ref, total, "TV"))
    assert tv.success, tv.message
    assert value(eq.derivative(model, tv, "Pressure", "volume_m3").action) * vp == pytest.approx(1., rel=1e-6)
    observables = [eq.SolvedStateObservable(k) for k in (h, s, v)]
    for direction in (D(t, 0., zeros, []), D(0., ref.pressure, zeros, [])):
        step = 1e-4
        checks = eq.solved_state_difference(c, ref, observables, direction, step, 1e-6, 10.)
        assert all(check.status == "passed" for check in checks), [(x.label, x.status, x.ratio) for x in checks]

        def gradient(offset: float) -> Any:
            shifted = replace(base, T=t+offset*direction.temperature_k, P=ref.pressure+offset*direction.pressure_pa)
            neighbor = eq.solve_equilibrium(model, shifted)
            assert neighbor.success and neighbor.phase_count == ref.phase_count
            return np.asarray(actions(eq.compile_problem(model, shifted), neighbor, [h, s, v], direction))

        exact = actions(c, ref, [h, s, v], direction, direction)
        fd = (8*(gradient(step/2)-gradient(-step/2))-(gradient(step)-gradient(-step)))/(6*step)
        assert exact == pytest.approx(fd, rel=1e-6, abs=1e-6)
    for first, expected in ((dt, 0.), (dp, vp)):
        hxp, sxp, vxp = actions(c, ref, [h, s, v], first, dp)
        vxt, = actions(c, ref, [v], first, dt)
        assert hxp == pytest.approx(expected - t*vxt, rel=1e-6, abs=1e-12)
        assert sxp == pytest.approx(-vxt, rel=1e-6, abs=1e-12)


@pytest.mark.parametrize("kind", ["enthalpy_j", "internal_energy_j"])
def test_ideal_gas_pressure_rank(kind: str) -> None:
    document = _core.ParameterDocument()
    document.base_choice = "ideal-gas"
    document.permittivity_choice = "none"
    document.component_ids = ["propane"]
    document.association_choice = document.electrolyte_choice = document.polar_choice = "none"
    mass = _core.ParameterEntry()
    mass.identity, mass.field, mass.index = "mass", "molar_mass", [0]
    mass.magnitude, mass.unit = 44.096, "gram / mole"
    document.entries = [mass]
    model = Pure(Parameters(_core.build_parameters(document), ("propane",), ()),
                 thermochemistry=records([IdealInterval(100., 550., True, True,
                     IdealCorrelation(IdealDIPPR107([45., 30., 500., 15., 1000.], 298.15, 0., 0.), 1e5))]))
    tp = eq.Problem(T=350., P=1e5, phases=[eq.Phase("V", kind="vapor")], feed=eq.Amounts({"propane": 1.}))
    ref = eq.solve_equilibrium(model, tp)
    assert ref.success, ref.message
    state = model.state(350., rho=ref.molar_densities[0])
    target: dict[str, Any] = {kind: state.total_enthalpy if kind == "enthalpy_j" else state.total_internal_energy}
    r = eq.solve_equilibrium(model, replace(tp, P=eq.Free(1e5), **target))
    assert not r.success and r.convergence.cause == "flash_pair_rank"
    assert r.jacobian_rank + 1 == r.unknown_count
    action = eq.derivative(model, r, "Pressure", kind)
    assert not r.coordinates and action.action is None and action.status == eq.SolvedStateActionStatus.RankDeficient
    # An ideal gas has no liquid seed for unknown-topology discovery.
    assert tp.feed is not None
    with pytest.raises(ParameterError, match="incompatible ideal gas specification"):
        eq.flash(model, feed=tp.feed, T=350., P=eq.Free(1e5), **target)
    point = StatePoint(model, feed=tp.feed)
    with pytest.raises(ParameterError, match="incompatible ideal gas specification"):
        point.update(temperature=350., pressure_guess=1e5,
                     **{"enthalpy" if kind == "enthalpy_j" else "internalEnergy": target[kind]})
    assert point.result is None


def failed(model: Mixture, r: Any) -> None:
    assert not r.success and r.declaration is None and r.temperature is None and r.pressure is None
    assert not any((r.amounts, r.mole_fractions, r.molar_densities, r.packing_fractions, r.coordinates,
                    r.phase_fractions, r.solid_amounts, r.multipliers))
    d = r.discovery
    assert d.declaration is None and d.candidate.success and d.candidate.amounts
    compiled = eq.compile_problem(model, d.candidate.declaration)
    for _, _, kind in TOTALS.values():
        read = r.system_property(compiled, kind)
        assert read.status == _core.SolvedStateActionStatus.CentralSolveUnavailable
        assert read.value is None and read.action is None
    assert d.candidate.system_property(compiled, K.SystemVolume).value is not None
    assert d.declarations[-1].attempts and d.declarations[-1].classified_residuals
    assert d.message and d.work["declaration_invocations"] >= len(d.declarations)


@pytest.mark.parametrize("budget", range(2, 11))
def test_full_endpoint_retains_partial_witnesses(budget: int) -> None:
    from pathlib import Path

    model = Mixture(Parameters.from_json(
        Path(__file__).parents[1] / "cases/phase-stability-cutover/inputs/phase-stability-neutral-ternary.json"))
    feed = eq.Amounts(dict.fromkeys(model.component_ids, 1 / 3))
    point = StatePoint(model, feed=feed, temperature=300., pressure=1e7, phase=eq.Discover(mode="fast", trial_budget=budget))
    assert not point.phaseLabels
    for result in (point.result, eq.flash(model, T=300., P=1e7, feed=feed, mode="fast", trial_budget=budget)):
        failed(model, result)
        assert result is not None and result.discovery is not None
        d = result.discovery
        assert d.work["trial_invocations"] == budget and d.final_round == len(d.rounds)-1
        assert d.rounds[-1].witnesses and d.rounds[-1].completed == (budget == 10)
        assert d.termination == ("descent_after_split" if budget == 10 else "incomplete")


def test_exhausted_outer_work() -> None:
    model, base, ref, totals = reference("liquid")
    assert base.feed is not None
    point = StatePoint(model, feed=base.feed, pressure=ref.pressure, enthalpy_j=totals["H"],
                       temperature_guess=255., phase=eq.Discover(declaration_budget=2))
    for result in (point.result, eq.flash(model, T=eq.Free(255.), P=ref.pressure, feed=base.feed,
                                          enthalpy_j=totals["H"], declaration_budget=2)):
        failed(model, result)
        assert result is not None and result.discovery is not None
        assert result.discovery.outer_points == [[255., ref.pressure]]
        assert result.discovery.final_round is None and "outer work exhausted" in result.message
        with pytest.raises(ValueError, match="no recorded declaration"):
            eq.derivative(model, result, "Temperature", "enthalpy_j")


@pytest.mark.parametrize("energy", [False, True])
def test_reaction_volume(energy: bool) -> None:
    from tests.native_inputs import A_RECORD, dimer_problem, twin_ethane

    model = twin_ethane(A_RECORD, [])
    base = dimer_problem(260., 5e6)
    tp = eq.solve_equilibrium(model, base)
    assert tp.success and base.feed is not None
    c = eq.compile_problem(model, base)
    hp, sp = actions(c, tp, [K.SystemEnthalpy, K.SystemEntropy], D(0., 1., [0., 0.], []))
    volume = value(tp.system_property(c, K.SystemVolume).value)
    assert hp - 260.*sp == pytest.approx(volume, rel=1e-10, abs=1e-12)
    spec: dict[str, Any] = {"volume_m3": volume}
    if energy:
        spec["internal_energy_j"] = tp.system_property(c, K.SystemInternalEnergy).value
    t = eq.Free(258.) if energy else 260.
    p = eq.Free(2.9e6)
    original = eq.solve_equilibrium(model, replace(base, T=t, P=p, **spec))
    check_state(original, tp)
    inputs: dict[str, Any] = {"temperature_guess": 258.} if energy else {"temperature": 260.}
    kwargs: dict[str, Any] = dict(feed=base.feed, reactions=base.reactions, neutral_reference=base.neutral_reference)
    point = StatePoint(model, **kwargs)
    point.update(pressure_guess=p.guess, **spec, **inputs)
    checked(point.result, tp)
    checked(eq.flash(model, T=t, P=p, **kwargs, **spec), tp)
    rx, = dimer_problem(260., None).reactions
    kwargs["reactions"] = [replace(rx, name="dimerization")]
    with pytest.raises(ParameterError, match="dimerization.*system-pressure"):
        eq.flash(model, T=t, P=p, **kwargs, **spec)
    with pytest.raises(ParameterError, match="dimerization.*system-pressure"):
        StatePoint(model, pressure_guess=p.guess, **kwargs, **spec, **inputs)


def solid_reference() -> tuple[Mixture, eq.Problem]:
    """Use the #375 temperature refit with its JANAF halite record.

    At 101300 Pa the declared saturation molality rises from 6.226 to
    6.280 mol/kg over 300–320 K. The feed crosses that boundary.
    """
    from tests.native_inputs import halite_calorics, halite_in_water, halite_solid, halite_water_record
    from tests.packets import parameters_json

    parameters = Parameters.from_json(parameters_json("held-2014-nacl-temperature-refit", 1),
                                      components=("water", "sodium-cation", "chloride-anion"))
    model = Mixture(parameters, thermochemistry=halite_water_record())
    base = halite_in_water(6.25, pressure=101300.)
    return model, replace(base, solids=[replace(halite_solid(), calorics=halite_calorics())])


@pytest.mark.parametrize("temperature,guess,present", [(300., 320., True), (320., 300., False)])
@pytest.mark.parametrize("kind", ["H", "S"])
def test_solid_switch(temperature: float, guess: float, present: bool, kind: str) -> None:
    model, base = solid_reference()
    base = replace(base, T=temperature)
    tp = eq.solve_equilibrium(model, base)
    assert tp.success and tp.solid_present == [present]
    c = eq.compile_problem(model, base)
    key, _, observable = TOTALS[kind]
    spec: dict[str, Any] = {key: tp.system_property(c, observable).value}
    original = eq.solve_equilibrium(model, replace(base, T=eq.Free(guess), **spec))
    check_state(original, tp)
    kwargs: dict[str, Any] = dict(feed=base.feed, solids=base.solids, neutral_reference=base.neutral_reference)
    point = StatePoint(model, pressure=base.P, temperature_guess=guess, **kwargs, **spec)
    for r in (point.result, eq.flash(model, T=eq.Free(guess), P=base.P, **kwargs, **spec)):
        checked(r, tp)
        assert r is not None and r.discovery is not None
        assert r.solid_present == [present] and r.solid_amounts == pytest.approx(tp.solid_amounts, rel=1e-10, abs=1e-12)
        assert r.discovery.face_changes and r.discovery.rounds[-1].solid_tests
        check_state(eq.solve_equilibrium(model, replace(base, T=value(r.temperature))), tp)
    ht = value(eq.derivative(model, tp, "SystemEnthalpy", "temperature_k").action)
    cp = value(eq.derivative(model, tp, "EquilibriumIsobaricHeatCapacity", "temperature_k").value)
    assert ht == pytest.approx(cp*c.feed_total, rel=1e-10, abs=1e-12)


def test_missing_solid_calorics() -> None:
    from tests.native_inputs import halite_in_water, halite_water_record, held

    model = held(thermochemistry=halite_water_record())
    base = halite_in_water(7.5)
    kwargs: dict[str, Any] = dict(feed=base.feed, solids=base.solids, neutral_reference=base.neutral_reference)
    with pytest.raises(ParameterError, match="halite.*thermal records"):
        eq.flash(model, T=eq.Free(302.15), P=base.P, **kwargs, enthalpy_j=0.)
    point = StatePoint(model, **kwargs)
    with pytest.raises(ParameterError, match="halite.*thermal records"):
        point.update(temperature_guess=302.15, pressure=base.P, enthalpy_j=0.)
    assert point.result is None



@pytest.mark.parametrize("pair", ["PV", "PU", "HS"])
def test_local_pair_disappearance(pair: str) -> None:
    """At the guessed TP there are two phases. The target is compressed liquid."""
    model, base, _, _ = reference("binary")
    base = replace(base, T=150., phases=[eq.Phase("L", kind="liquid")])
    tp = eq.solve_equilibrium(model, base)
    c = eq.compile_problem(model, base)
    assert tp.success and base.feed is not None
    props = {k: value(tp.system_property(c, obs).value) for k, (_, _, obs) in TOTALS.items() if k in pair}
    targets: dict[str, Any] = {TOTALS[k][0]: total for k, total in props.items()}
    spec: dict[str, Any] = {TOTALS[k][1]: total for k, total in props.items()}
    p = eq.Free(1e6) if pair == "HS" else 1e6
    spec["pressure_guess" if pair == "HS" else "pressure"] = 1e6
    point = StatePoint(model, feed=base.feed, temperature_guess=180., **spec)
    for result in (point.result, eq.flash(model, feed=base.feed, T=eq.Free(180.), P=p, **targets)):
        checked(result, tp)
        assert result is not None and result.discovery is not None
        assert any(v.convergence.cause == "phase_disappeared" for v in result.discovery.declarations)
        assert not result.discovery.failures


def test_exhausted_quality_check_retains_candidate() -> None:
    model, base, _, _ = reference("pure-split")
    assert base.feed is not None
    point = StatePoint(model, feed=base.feed, temperature=300., phaseFraction=.3, phase=eq.Discover(trial_budget=1))
    for r in (point.result, eq.flash(model, T=300., P=eq.Free(), feed=base.feed, phase_fraction=.3, trial_budget=1)):
        failed(model, r)
        assert r is not None and r.discovery is not None
        report = r.discovery.rounds[-1]
        assert not report.completed and report.message == "trial budget exhausted"
        assert len(report.trials) == 1 and r.discovery.work["trial_invocations"] == 1
        assert r.discovery.candidate.phase_fractions == pytest.approx([.7, .3], rel=1e-10, abs=1e-12)


@pytest.mark.parametrize("quality", [0., .25, 1.])
@pytest.mark.parametrize("binary", [False, True])
def test_unguessed_temperature_quality(binary: bool, quality: float) -> None:
    model = methane_ethane("methane", "ethane") if binary else propane()
    feed = eq.Amounts(dict.fromkeys(model.component_ids, 1 / len(model.component_ids)))
    for temperature in (range(106, 227, 4) if binary else range(200, 341, 4)):
        point = StatePoint(model, feed=feed, temperature=temperature, phaseFraction=quality)
        r = point.result
        assert r is not None and r.success and r.discovery is not None, temperature
        assert r.phase_fractions == pytest.approx([1 - quality, quality], rel=1e-10, abs=1e-12)
        assert r.molar_densities[0] > r.molar_densities[1]
        assert r.discovery.rounds[-1].no_descent_in_trial_set


@pytest.mark.parametrize(("quality", "first"), [(0., 16), (1., 10)])
def test_unguessed_pressure_quality(quality: float, first: int) -> None:
    model = methane_ethane("methane", "ethane")
    # All bubble and dew points admitted by the unguessed declared solve on this grid.
    for pressure in np.geomspace(1e5, 4e6, 25)[first:]:
        point = StatePoint(model, fraction=(.5, .5), pressure=float(pressure), phaseFraction=quality)
        r = point.result
        assert r is not None and r.success and r.discovery is not None, pressure
        assert r.phase_fractions == pytest.approx([1 - quality, quality], rel=1e-10, abs=1e-12)
        assert r.molar_densities[0] > r.molar_densities[1]
        assert r.discovery.rounds[-1].no_descent_in_trial_set
