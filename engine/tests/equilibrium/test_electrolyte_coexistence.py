"""Charged liquid stability, two-liquid continuation and vapor incipience."""
import math
from dataclasses import replace
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, _core, equilibrium as eq
from tests.equilibrium.test_neutral_coexistence import CASES, SOLVED, package_rows, record_solved
from tests.equilibrium.test_prescribed_liquid_composition import FEED, P, PHASES, ROW, SPECIES, T, estimates, flash, value
from tests.equilibrium.test_prescribed_liquid_composition import khudaida_model as khudaida_model
from tests.native_inputs import same

# The water-rich feed is beyond the row 7 water-rich end of the tie line.
WATER_RICH_FEED = (.885, .001, .0002, .0569, .0569)


@pytest.mark.parametrize("feed,inside", ((FEED, True), (WATER_RICH_FEED, False)), ids=("inside", "outside"))
def test_khudaida_liquid_stability(khudaida_model: Mixture, feed: tuple[float, ...], inside: bool, evidence: Any) -> None:
    problem = eq.Problem(T=T, P=P, feed=eq.Amounts(dict(zip(SPECIES, feed, strict=True))),
                         phases=[eq.Phase("L", kind="liquid")], row_tolerance=ROW)
    compiled = eq.compile_problem(khudaida_model, problem)
    result = compiled.solve()
    assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
    report = eq.stability_test(compiled, result)
    evidence.observe(f"khudaida/stability/{inside}", feed=feed, descent=report.descent,
                     trials=[trial.quantities for trial in report.trials])
    if inside:
        assert any(trial.resolved_descent and
                   trial.quantities["tpd_over_rt"] < -trial.quantities["descent_error_estimate_over_rt"]
                   for trial in report.trials), report.message
    else:
        assert report.no_descent_in_trial_set, report.message


@pytest.mark.release
def test_khudaida_liquids_at_vapor_incipience(khudaida_model: Mixture, evidence: Any) -> None:
    model = khudaida_model
    initial, _ = flash(model, FEED)
    x0 = initial.phase_mole_fractions(0)
    liquid = model.state(T, rho=initial.molar_densities[0], x=x0)
    assert liquid.log_fugacity_coefficient is not None
    fugacity = [P * x * math.exp(phi) for x, phi in zip(x0[:3], liquid.log_fugacity_coefficient[:3], strict=True)
                if phi is not None]
    assert len(fugacity) == 3
    p_guess = sum(fugacity)
    liquid_phases = [replace(phase, composition_guess=initial.phase_mole_fractions(i),
                             packing_guess=initial.packing_fractions[i]) for i, phase in enumerate(PHASES)]
    vapor = eq.Phase("incipient-vapor", kind="vapor", support=SPECIES[:3], amount=eq.Pinned(0.),
                     composition_guess=[f / p_guess for f in fugacity])
    problem = eq.Problem(T=T, P=eq.Free(p_guess), feed=eq.Amounts(dict(zip(SPECIES, FEED, strict=True))),
                         phases=[*liquid_phases, vapor], row_tolerance=ROW)
    compiled = eq.compile_problem(model, problem)
    result = compiled.solve()
    assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
    assert result.pressure is not None and result.amounts[1] > 0. and result.amounts[0] > 0.
    assert result.amounts[2] == 0.
    labels = ("water-rich", "organic-rich", "incipient-vapor")
    rows = package_rows(CASES / "khudaida/results", "khudaida-vlle")
    assert any(row["quantity"] == "pressure" and row["use"] == "gate" for row in rows)
    for row in rows:
        if row["use"] == "gate":
            a, b = float(row["value"]), float(row["engine_reference"])
            assert math.isfinite(a) and math.isfinite(b)
            assert abs(a - b) <= SOLVED * max(abs(a), abs(b)), row
    record_solved(evidence, "khudaida-row-7-vlle", result, labels, rows)
    xs = [result.phase_mole_fractions(i) for i in range(3)]
    assert xs[2][3:] == [0., 0.]
    assert all(math.dist(a, b) > .01 for i, a in enumerate(xs) for b in xs[:i])
    split, _ = flash(model, FEED, pressure=result.pressure)
    assert result.molar_densities[0] > result.molar_densities[1] > result.molar_densities[2]
    logs, salt = [], []
    for i, (x, branch) in enumerate(zip(xs, ("liquid", "liquid", "vapor"), strict=True)):
        state = model.state(T, P=result.pressure, x=x, phase=branch)
        same(evidence, f"khudaida/vlle/{i}/density-root", result.molar_densities[i], state.molar_density, 0., 1e-8,
             pressure=result.pressure, composition=x)
        assert state.log_fugacity_coefficient is not None
        log_f = [math.log(y) + phi for y, phi in zip(x[:3], state.log_fugacity_coefficient[:3], strict=True)
                 if phi is not None]
        assert len(log_f) == 3
        logs.append(log_f)
        if branch == "liquid":
            # Na+ and Cl- enter both liquids, so their neutral sum must close between them.
            ions = [phi for phi in state.log_fugacity_coefficient[3:] if phi is not None]
            assert len(ions) == 2
            salt.append(math.fsum(math.log(y) + phi for y, phi in zip(x[3:], ions, strict=True)))
            same(evidence, f"khudaida/vlle/{i}/lle-density", result.molar_densities[i], split.molar_densities[i], 0., 1e-8)
            for species, a, b in zip(SPECIES, x, split.phase_mole_fractions(i), strict=True):
                same(evidence, f"khudaida/vlle/{i}/lle/{species}", a, b, 0., 1e-8)
    for phase in (1, 2):
        for species, first, other in zip(SPECIES[:3], logs[0], logs[phase], strict=True):
            same(evidence, f"khudaida/vlle/{phase}/log-fugacity/{species}", other, first, ROW, 0.)
    same(evidence, "khudaida/vlle/1/log-fugacity/NaCl", salt[1], salt[0], ROW, 0.)
    report = eq.stability_test(compiled, result)
    evidence.observe("khudaida/vlle/stability", descent=report.descent, trials=[t.quantities for t in report.trials])
    assert report.no_descent_in_trial_set, report.message


type IonicPoint = tuple[eq.EquilibriumResult, eq.EquilibriumNumericalEstimates]


def _compare_ionic(evidence: Any, key: str, point: IonicPoint, reference: IonicPoint) -> list[str]:
    """Compare the original physical states in phase order, including trace ions."""
    a, ea = point
    b, eb = reference
    failures = []
    for field, left, right, errors_a, errors_b, scale in (
        ("temperature", [value(a.temperature)], [value(b.temperature)], [ea.temperature], [eb.temperature], T),
        ("pressure", [value(a.pressure)], [value(b.pressure)], [ea.pressure], [eb.pressure], P),
        ("amount", a.amounts, b.amounts, ea.amounts, eb.amounts, 1.),
        ("composition", a.mole_fractions, b.mole_fractions, ea.composition, eb.composition, 1.),
        ("density", a.molar_densities, b.molar_densities, ea.densities, eb.densities, None),
    ):
        for i, (x, y, ex, ey) in enumerate(zip(left, right, errors_a, errors_b, strict=True)):
            magnitude = max(abs(x), abs(y))
            limit = max(1e-10 * magnitude, 1e-12 * (magnitude if scale is None else scale))
            delta = abs(x - y)
            resolved = ex.resolved and ey.resolved
            radius = ex.absolute + ey.absolute
            name = f"{key}/{field}/{i}"
            evidence.compare(name, x, y, difference=delta, limit=limit, resolved=resolved,
                             errors=[ex.absolute, ey.absolute], paired=delta > limit, causes=[ex.cause, ey.cause])
            if not (resolved and math.isfinite(delta) and math.isfinite(radius) and delta <= max(limit, radius)):
                failures.append(name)
    return failures


def _ionic_closure(
    model: Mixture, compiled: _core.CompiledSystem, point: IonicPoint, feed: tuple[float, ...], evidence: Any, key: str,
) -> list[str]:
    state, errors = point
    n, rho = state.amounts, state.molar_densities
    x = [state.phase_mole_fractions(p) for p in range(2)]
    distance = math.dist(x[0], x[1])
    charge = [abs(side[3] - side[4]) for side in x]
    balance = [abs(sum(n[p] * x[p][i] for p in range(2)) - amount) / sum(feed) for i, amount in enumerate(feed)]
    evidence.observe(key, feed=feed, distance=distance, charge=charge, balance=balance, row_limit=ROW)
    failures = []
    if not (len(n) == 2 and all(v > 0 for v in n) and distance > .01 and rho[0] > rho[1]
            and x[0][0] > x[1][0] and x[0][3] > x[1][3]):
        failures.append(key + "/phase-identity")
    if not all(r <= ROW for r in charge + balance):
        failures.append(key + "/charge-or-balance")

    # Re-evaluate each liquid at the accepted density and T, independently of the equilibrium rows.
    t = value(state.temperature)
    liquids = [model.state(t, rho=rho[p], x=x[p], derived_properties=True) for p in range(2)]
    pressure = [abs(liquid.pressure - value(state.pressure)) / (rho[p] * R * t) for p, liquid in enumerate(liquids)]
    phi_a, phi_b = (liquid.log_fugacity_coefficient for liquid in liquids)
    if phi_a is None or phi_b is None or min(n) <= 0:
        return failures + [key + "/stationarity-unavailable"]
    drops = [math.log(x[0][i] * liquids[0].pressure / (x[1][i] * liquids[1].pressure))
             + value(phi_a[i]) - value(phi_b[i]) for i in range(len(SPECIES))]
    floors = {(row.phase, row.index): floor for row, floor in zip(compiled.rows, errors.row_floor, strict=True)
              if row.kind == _core.RowKind.Chemical}
    limits = [sum(ROW / (n[p] * x[p][i]) + floors[p, i] for p in range(2)) for i in range(len(SPECIES))]
    # The phase potential cancels only for the neutral NaCl sum.
    residuals = [*drops[:3], sum(drops[3:])]
    allowances = [*limits[:3], sum(limits[3:])]
    evidence.observe(key + "/stationarity", pressure=pressure, log_fugacity=residuals, allowances=allowances)
    if not all(r <= ROW for r in pressure):
        failures.append(key + "/pressure")
    if not all(math.isfinite(limit) and abs(r) <= limit for r, limit in zip(residuals, allowances, strict=True)):
        failures.append(key + "/fugacity")
    return failures


@pytest.mark.release
@pytest.mark.parametrize("control", ("salt", "temperature"))
def test_khudaida_ionic_pair_follows_salt_and_temperature(khudaida_model: Mixture, control: str, evidence: Any) -> None:
    """Follow the declared two-liquid branch. The 1 K extension exceeds the packet's reported temperature."""
    model = khudaida_model

    def declared(q: float, kelvin: float | None = None) -> tuple[eq.Problem, tuple[float, ...]]:
        feed = FEED
        t = T
        if control == "salt":
            feed = (*FEED[:3], FEED[3] + .001 * q, FEED[4] + .001 * q)
        else:
            t = T + q if kelvin is None else kelvin
        problem = eq.Problem(T=t, P=P, feed=eq.Amounts(dict(zip(SPECIES, feed, strict=True))),
                             phases=PHASES, row_tolerance=ROW)
        return problem, feed

    start, target = declared(0.)[0], declared(1.)[0]
    natural = eq.Continuation(initial_step=.05, minimum_step=1e-6, max_steps=600, max_retries_per_step=10)
    arc = eq.Continuation(
        parameterization="arclength", initial_axis="lever:0" if control == "salt" else "temperature",
        initial_step=.05, minimum_step=1e-6, max_steps=600, max_retries_per_step=10, maximum_step=.05,
        resolution=1e-6, temperature_bounds=(292.15, 295.15), pressure_bounds=(1e4, 1e7),
    )
    failures = []
    endpoints: dict[str, IonicPoint] = {}
    for options in (natural, arc):
        mode = options.parameterization
        key = f"khudaida/{control}/{mode}"
        path = eq.continue_equilibrium(model, start, target, options)
        evidence.observe(key, **path.to_dict())
        values = path.path_values
        kelvin = mode == "arclength" and control == "temperature"
        q = [v - T if kelvin else v for v in values]
        if not (path.success and path.stop == eq.ContinuationStop.reached_target and not path.events
                and not path.monitor.scans and all(a.trials == a.searches == 0 for a in path.attempt_log)):
            failures.append(key + "/termination")
        if not any(0. < v < 1. for v in q[1:-1]) or not all(b > a for a, b in zip(q, q[1:])):
            failures.append(key + "/interior")
        if values:
            if kelvin:
                ends = math.isclose(values[0], T, rel_tol=1e-10) and math.isclose(values[-1], T + 1., rel_tol=1e-10)
            else:
                ends = abs(values[0]) <= 1e-10 and abs(values[-1] - 1.) <= 1e-10
            if not ends:
                failures.append(key + "/endpoints")
        for i, (fraction, state) in enumerate(zip(q, path.states, strict=True)):
            node = f"{key}/{i}"
            problem, feed = declared(fraction, values[i] if kelvin else None)
            compiled = eq.compile_problem(model, problem)
            cold = compiled.solve()
            evidence.observe(node + "/cold", q=fraction, **cold.to_dict())
            if mode == "arclength":
                # Remove just the released lever or T, leaving the fixed-control multipliers in place.
                y = list(state.coordinates)
                del y[compiled.primal_size]
                errors = compiled.numerical_estimates(y, value(state.temperature), value(state.pressure), state.amounts,
                                                       state.mole_fractions, state.molar_densities, state.packing_fractions)
            else:
                errors = estimates(compiled, state)
            evidence.observe(node + "/estimates", cause=errors.cause, residuals=errors.residuals, floors=errors.row_floor)
            if errors.cause:
                failures.append(node + "/estimates")
            else:
                point = state, errors
                failures.extend(_ionic_closure(model, compiled, point, feed, evidence, node))
                if i == 0 or (path.success and i == len(q) - 1):
                    end = "start" if i == 0 else "target"
                    if mode == "natural":
                        endpoints[end] = point
                    elif end in endpoints:
                        failures.extend(_compare_ionic(evidence, node + "/natural", point, endpoints[end]))
            if not (cold.success and cold.requested_tolerance_met and cold.reduced_hessian_minimum > 0):
                failures.append(node + "/cold")
            if cold.success:
                cold_errors = estimates(compiled, cold)
                if cold_errors.cause:
                    evidence.observe(node + "/cold-estimates", cause=cold_errors.cause)
                    failures.append(node + "/cold-estimates")
                elif not errors.cause:
                    failures.extend(_compare_ionic(evidence, node + "/cold", (state, errors), (cold, cold_errors)))
    assert not failures, failures
