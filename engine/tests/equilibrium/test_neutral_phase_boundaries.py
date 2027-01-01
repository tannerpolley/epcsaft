"""Matched model comparisons for neutral phase boundaries and their derivatives."""
import json
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, Pure
from epcsaft import equilibrium as eq
from tests.eos.test_neutral_properties import STATE_FIELDS, compare_fixed, new_rows, neutral_model
from tests.equilibrium.test_neutral_coexistence import CROSS, SOLVED, cross_model, fugacity_closure, record_solved, stability
from tests.equilibrium.test_phase_diagrams_critical import gross
from tests.equilibrium.test_prescribed_liquid_composition import estimates, value
from tests.native_inputs import same
from tests.packets import parameters_json

ESTERIFICATION = json.loads((CROSS / "inputs/grob-hasse-esterification.json").read_text())
ESTERIFICATION_REQUEST, = ESTERIFICATION["requests"]


@pytest.mark.parametrize("case", ("water", "ethanol", "C5"))
def test_neutral_saturation(case: str, evidence: Any) -> None:
    model = neutral_model(case)
    assert isinstance(model, Pure)
    for name, rows in new_rows(case, "saturation").items():
        T = float(rows[0]["temperature_K"])
        pressure = float(next(r["value"] for r in rows if r["package"] == "Clapeyron" and r["quantity"] == "pressure"))
        problem = model.saturation(T)
        problem.P = eq.Free(pressure)
        problem.row_tolerance = 1e-12
        result = eq.solve_equilibrium(model, problem)
        record_solved(evidence, name, result, ("liquid", "vapor"), rows)
        assert result.molar_densities[0] > result.molar_densities[1]
        fugacity_closure(evidence, name, model, result, ("liquid", "vapor"), 1e-10)


def bubble(model: Mixture, T: float, x: tuple[float, ...], pressure: float) -> eq.Problem:
    problem = eq.bubble_point(T=T, liquid=eq.Phase("L", kind="liquid"),
                             feed=eq.MoleFractions(dict(zip(model.component_ids, x, strict=True))))
    problem.P = eq.Free(pressure)
    problem.row_tolerance = 1e-12
    return problem


@pytest.mark.parametrize("case", ("CO2_N2", "acetone_pentane"))
def test_polar_bubble(case: str, evidence: Any) -> None:
    model = neutral_model(case)
    for name, rows in new_rows(case, "bubble").items():
        anchor = rows[0]
        T = float(anchor["temperature_K"])
        x = tuple(map(float, anchor["x"].split()))
        pressure = float(next(r["value"] for r in rows if r["quantity"] == "pressure"))
        result = eq.solve_equilibrium(model, bubble(model, T, x, pressure))
        record_solved(evidence, name, result, ("liquid", "vapor"), rows)
        assert result.molar_densities[0] > result.molar_densities[1]
        assert abs(result.phase_mole_fractions(0)[0] - result.phase_mole_fractions(1)[0]) > 0.01
        fugacity_closure(evidence, name, model, result, ("liquid", "vapor"), 1e-10)


@pytest.mark.parametrize("above", (False, True))
def test_carbon_dioxide_nitrogen_descent_at_bubble_boundary(above: bool, evidence: Any) -> None:
    model = neutral_model("CO2_N2")
    rows = new_rows("CO2_N2", "bubble")["CO2_N2-bubble-240.0"]
    P = float(next(r["value"] for r in rows if r["quantity"] == "pressure"))
    report = stability(model, 240., P * (1.01 if above else .99), (.95, .05))
    evidence.observe("carbon-dioxide/nitrogen/bubble-stability", pressure_pa=P, above=above,
                     descent=report.descent, trials=[t.quantities for t in report.trials])
    if above:
        assert report.no_descent_in_trial_set, report.message
    else:
        assert report.witnesses, report.message


def test_bubble_boundary_actions(evidence: Any) -> None:
    model = neutral_model("CO2_N2")
    rows = new_rows("CO2_N2", "bubble")["CO2_N2-bubble-240.0"]
    pressure = float(next(r["value"] for r in rows if r["quantity"] == "pressure"))
    problem = bubble(model, 240., (.95, .05), pressure)
    state = eq.solve_equilibrium(model, problem)
    assert state.success and state.amounts == [1., 0.]
    warm = eq.BoundaryPath(eq.SolvedStateActionDirection(1., 0., [0., 0.], []))
    raise_p = eq.BoundaryPath(eq.SolvedStateActionDirection(0., 1., [0., 0.], []))
    event = eq.BoundaryEvent(eq.BoundaryKind.PhaseAppears, "V", state, warm)
    dp_dt = eq.derivative(model, state, "Pressure", "temperature_k").action
    assert dp_dt is not None
    location = eq.BoundaryLocation("pressure_pa", raise_p, warm)
    fraction = ("PhaseFraction", "V")
    cp = "EquilibriumIsobaricHeatCapacity"
    result = eq.boundary_actions(model, event, [
        fraction, ("PhaseCompressibilityFactor", "V"),
        ("PhaseLogFugacityCoefficient", "V", "nitrogen"), ("PhaseMolarDensity", "L"), cp,
    ], location)
    assert result.event.status == eq.BoundaryStatus.Transverse, result.event.cause
    assert result.location is not None and result.location.denominator.resolved
    same(evidence, "bubble/event/pressure_pa_per_k", result.location.action, dp_dt, rtol=1e-10)
    left, right = result.event.before, result.event.after
    assert left.actions is not None and right.actions is not None
    absent_share = left.actions.results[0]
    assert absent_share.status == eq.SolvedStateActionStatus.Available
    assert absent_share.value == absent_share.action == 0
    for absent in left.actions.results[1:3]:
        assert absent.status == eq.SolvedStateActionStatus.PhaseBoundaryNotDifferentiable
        assert absent.value is absent.action is None
    assert left.actions.results[3].action is not None
    share, z, ln_phi, density, right_cp = right.actions.results
    for heat_capacity in (left.actions.results[-1], right_cp):
        assert heat_capacity.status == eq.SolvedStateActionStatus.Available
        assert heat_capacity.value is not None and heat_capacity.action is not None
    assert share.value == 0 and share.action is not None and share.action > 0
    same(evidence, "bubble/event/vapor_fraction_per_arc", share.action, right.indicator.slope, rtol=1e-10)
    vapor = model.state(240., rho=state.molar_densities[1], x=state.phase_mole_fractions(1))
    same(evidence, "bubble/event/vapor_Z", z.value, vapor.compressibility_factor, rtol=1e-10)
    assert vapor.log_fugacity_coefficient is not None
    same(evidence, "bubble/event/vapor_ln_phi_N2", ln_phi.value, vapor.log_fugacity_coefficient[1], rtol=1e-10)
    assert z.action is not None and ln_phi.action is not None and density.action is not None
    assert density.action != left.actions.results[3].action

    rejected = eq.BoundaryEvent(event.kind, "V", state, warm, bracket=(-1., 1.),
                                status=eq.BoundaryStatus.InconsistentEventSide, cause="negative_after_amount")
    blocked = eq.boundary_actions(model, rejected, [fraction], location)
    assert (blocked.event.status, blocked.event.cause) == (rejected.status, rejected.cause)
    assert blocked.event.bracket == rejected.bracket and blocked.event.boundary.pressure == state.pressure
    assert blocked.event.before.actions is blocked.event.after.actions is None
    assert blocked.location is not None and blocked.location.action is None

    tangent = eq.BoundaryPath(eq.SolvedStateActionDirection(1., dp_dt, [0., 0.], []))
    grazing = eq.BoundaryEvent(event.kind, "V", state, tangent)
    refused = eq.boundary_actions(model, grazing, ["PhaseAmount"]).event
    assert refused.status == eq.BoundaryStatus.GrazingEvent and refused.cause == "grazing_event"
    assert refused.before.actions is refused.after.actions is None
    assert refused.boundary.pressure == state.pressure
    assert eq.derivative(model, state, "Pressure", "temperature_k").action == dp_dt
    for invalid in ("PhaseFraction", ("PhaseLogFugacityCoefficient", "V"), ("PhaseFraction", "V", "nitrogen")):
        with pytest.raises(ValueError, match="observable"):
            eq.boundary_actions(model, event, [invalid])

    # The after side needs fixed pressure and a free vapor amount.
    inconsistent = eq.BoundaryEvent(event.kind, "V", state, warm, after=eq.BoundaryBranch(state.declaration))
    failed = eq.boundary_actions(model, inconsistent, [fraction], location).event
    expected = (eq.BoundaryStatus.InconsistentEventSide, "inconsistent_event_side")
    assert (failed.status, failed.cause) == expected
    for source in (failed, inconsistent):
        refusal = eq.boundary_actions(model, source, [fraction, cp], location)
        assert (refusal.event.status, refusal.event.cause) == expected
        assert refusal.event.before.actions is refusal.event.after.actions is None
        assert refusal.location is not None and refusal.location.action is None
    for source in (rejected, blocked.event):
        with pytest.raises(ValueError, match="observable"):
            eq.boundary_actions(model, source, ["PhaseFraction"], location)


def test_carbon_dioxide_nitrogen_bubble_pressure_actions(evidence: Any) -> None:
    model = neutral_model("CO2_N2")
    rows = new_rows("CO2_N2", "bubble")["CO2_N2-bubble-240.0"]
    P = float(next(r["value"] for r in rows if r["quantity"] == "pressure"))
    T, x = 240., .95
    state = eq.solve_equilibrium(model, bubble(model, T, (x, 1-x), P))
    assert state.success, state.message
    for label, step, direction, dt, dx in (
        ("temperature", .02, "temperature_k", 1., 0.),
        ("composition", 2e-4, eq.SolvedStateActionDirection(0., 0., [1., -1.], []), 0., 1.),
    ):
        exact = eq.derivative(model, state, "Pressure", direction)
        assert exact.action is not None, exact.diagnostic_message
        differences = []
        for h in (step, step / 2):
            pressure = []
            for sign in (-1, 1):
                adjusted = x + sign*h*dx
                result = eq.solve_equilibrium(model, bubble(model, T + sign*h*dt, (adjusted, 1-adjusted), P))
                assert result.success and result.pressure is not None, result.message
                pressure.append(result.pressure)
            differences.append((pressure[1] - pressure[0]) / (2*h))
        coarse, fine = differences
        extrapolated = (4*fine - coarse) / 3
        # For a centered stencil the h² term estimates the truncation of the half-step derivative.
        allowance = abs(fine - coarse) / 3
        same(evidence, f"carbon-dioxide/nitrogen/dP/d{label}", exact.action, extrapolated,
             allowance, 0., steps=[step, step / 2], differences=differences)
        assert allowance <= 1e-4 * abs(exact.action)


@pytest.mark.parametrize("case, operation, branches, guesses, P", (
    ("DMSO_heptane", "lle", ("liquid", "liquid"), ((.97, .03), (.056, .944)), 101325.),
    ("C4", "vlle", ("liquid", "liquid", "vapor"), ((.99936, .00064), (.31960, .68040), (.98, .02)), 3200.),
    ("three_liquids", "multiphase", ("liquid", "liquid", "liquid"),
     ((.90, .06, .04), (.11, .83, .06), (.14, .12, .74)), 1e7),
))
def test_declared_neutral_coexisting_phases(
    case: str, operation: str, branches: tuple[str, ...], guesses: tuple[tuple[float, ...], ...],
    P: float, evidence: Any,
) -> None:
    model = neutral_model(case)
    for name, rows in new_rows(case, operation).items():
        anchor = rows[0]
        T = float(anchor["temperature_K"])
        labels = ("first", "second", "third")[:len(branches)]
        phases = [eq.Phase(label, kind=branch, composition_guess=guess,
                           amount=eq.Pinned(0.) if branch == "vapor" else eq.Free())
                  for label, branch, guess in zip(labels, branches, guesses, strict=True)]
        feed = eq.Amounts(dict.fromkeys(model.component_ids, 1/len(model.component_ids)))
        problem = eq.Problem(T=T, P=eq.Free(P) if operation == "vlle" else P, feed=feed, phases=phases,
                             row_tolerance=1e-10)
        result = eq.solve_equilibrium(model, problem)
        record_solved(evidence, name, result, labels, rows)
        xs = [result.phase_mole_fractions(i) for i in range(len(phases))]
        assert all(math.dist(a,b) > 1e-2 for i,a in enumerate(xs) for b in xs[:i])
        fugacity_closure(evidence, name, model, result, branches, 1e-10)
        if operation == "multiphase":
            report = eq.stability_test(eq.compile_problem(model, problem), result)
            evidence.observe(f"{name}/stability", descent=report.descent, trials=[t.quantities for t in report.trials])
            assert report.no_descent_in_trial_set, report.message


@pytest.mark.release
def test_ethanol_butane_critical_locus(evidence: Any) -> None:
    model = neutral_model("C2")
    for name, rows in new_rows("C2", "critical").items():
        x = tuple(map(float, rows[0]["x"].split()))
        declaration = eq.CriticalDeclaration()
        declaration.density_guess_mol_per_m3 = 4700.
        problem = eq.Problem(T=eq.Free(480.), P=eq.Free(5e6), critical=declaration,
                             feed=eq.Amounts(dict(zip(model.component_ids, x, strict=True))),
                             phases=[eq.Phase("F", kind="liquid")], row_tolerance=1e-11)
        result = eq.solve_equilibrium(model, problem)
        assert result.success and result.critical is not None, (result.message, result.classified_residuals)
        assert abs(result.critical.eigenvalues[0]) <= result.critical.zero_band
        for row in rows:
            value = {"temperature": result.temperature, "pressure": result.pressure, "rho": result.molar_densities[0]}[row["quantity"]]
            same(evidence, f'{name}/{row["package"]}/{row["quantity"]}', value, float(row["value"]), 0., SOLVED)


@pytest.mark.parametrize("case, operation, state_id, pressure", (
    ("C2", "fixed", "C2-0.5-common-liquid", 1414326.6655443707),
    ("acetone_propanal", "liquid", "acetone_propanal-liquid-300.0", 1e5),
    tuple(ESTERIFICATION_REQUEST[key] for key in ("case", "operation", "id", "P")),
))
def test_neutral_exchange_at_package_fugacities(
    case: str, operation: str, state_id: str, pressure: float, evidence: Any,
) -> None:
    rows = new_rows(case, operation)[state_id]
    anchor = [r for r in rows if r["package"] == "Clapeyron"]
    labels: tuple[str, ...]
    if operation == "lle":
        model = cross_model(case, inputs=ESTERIFICATION)
        T = ESTERIFICATION_REQUEST["T"]
        labels = ("water-rich", "water-poor")
        feed = ESTERIFICATION_REQUEST["feed"]
        nu = ESTERIFICATION_REQUEST["stoichiometry"]
        guesses = ESTERIFICATION_REQUEST["guesses"]
        anchor = [r for r in anchor if r["phase"] == labels[0]]
        fractions = {int(r["component"]): float(r["value"]) for r in anchor if r["quantity"] == "x"}
        x = tuple(fractions[i] for i in range(len(nu)))
    else:
        model = Mixture(neutral_model(case).parameters)
        T = float(rows[0]["temperature_K"])
        labels, feed, nu, guesses = ("liquid",), (1., 0.), (-1., 1.), ((.7, .3),)
        x = tuple(map(float, rows[0]["x"].split()))
    if operation == "liquid":
        state = model.state(T, P=pressure, x=x, phase="liquid")
        for row in rows:
            value = getattr(state, STATE_FIELDS.get(row["quantity"], row["quantity"]))
            if row["component"]:
                value = None if value is None else value[int(row["component"])]
            compare_fixed(evidence, row, value)
    lnphi = {int(r["component"]): float(r["value"]) for r in anchor if r["quantity"] == "lnphi"}
    # The stoichiometric sum is zero, so the common P/(RT) factor cancels.
    K = math.exp(sum(n * (math.log(xi) + lnphi[i]) for i, (n, xi) in enumerate(zip(nu, x, strict=True))))
    ids = model.component_ids
    problem = eq.Problem(T=T, P=pressure,
                         phases=[eq.Phase(label, kind="liquid", composition_guess=guess)
                                 for label, guess in zip(labels, guesses, strict=True)],
                         feed=eq.Amounts(dict(zip(ids, feed, strict=True))),
                         reactions=[eq.Reaction(dict(zip(ids, nu, strict=True)), equilibrium_constant=K)])
    result = eq.solve_equilibrium(model, problem)
    assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
    if operation == "lle":
        coexistence = [r for r in rows if r["quantity"] in {"rho", "x"}]
        assert {r["package"] for r in coexistence} == {"Clapeyron", "FeOs"}
        assert all(amount > 0. for amount in result.amounts)
        assert math.dist(result.phase_mole_fractions(0), result.phase_mole_fractions(1)) > 1e-2
        record_solved(evidence, state_id, result, labels, coexistence)
    else:
        same(evidence, f"{case}/reaction/x_{ids[0]}", result.phase_mole_fractions(0)[0], x[0], 0., SOLVED, K=K, lnphi=lnphi)


@pytest.mark.release
@pytest.mark.parametrize("mode, property_name", (("ph", "enthalpy_j"), ("ps", "entropy_j_per_k")))
def test_methane_ethane_caloric_flash(mode: str, property_name: str, evidence: Any) -> None:
    model = neutral_model("methane_ethane")
    for name, rows in new_rows("methane_ethane", mode).items():
        target = float(next(r["target"] for r in rows if r["package"] == "Clapeyron"))
        phases = [eq.Phase("liquid", kind="liquid"), eq.Phase("vapor", kind="vapor")]
        problem = eq.Problem(T=eq.Free(179.), P=1e6, phases=phases, row_tolerance=1e-10,
                             feed=eq.Amounts({"methane": .5, "ethane": .5}),
                             enthalpy_j=target if property_name == "enthalpy_j" else None,
                             entropy_j_per_k=target if property_name == "entropy_j_per_k" else None)
        result = eq.solve_equilibrium(model, problem)
        coexistence = [r for r in rows if r["quantity"] in {"rho", "x"}]
        record_solved(evidence, name, result, ("liquid", "vapor"), coexistence)
        fugacity_closure(evidence, name, model, result, ("liquid", "vapor"), 1e-10)
        assert result.amounts[0] > 0 and result.amounts[1] > 0
        for row in rows:
            value = {"temperature": result.temperature, "beta_vapor": result.amounts[1]}.get(row["quantity"])
            if value is not None and row["use"] == "gate":
                same(evidence, f'{name}/{row["package"]}/{row["quantity"]}', value, float(row["value"]), 0., SOLVED)



@pytest.mark.release
@pytest.mark.parametrize("region, T, branches, starts", (
    ("LL", 364., ("liquid", "liquid"), ((.98,.01,.01), (.5,.03,.47))),
    ("LLV", 364.2, ("liquid", "liquid", "vapor"), ((.98,.01,.01), (.5,.03,.47), (.713829,.039282,.246889))),
    ("LV", 365., ("liquid", "vapor"), ((.98,.01,.01), (.713829,.039282,.246889))),
    ("V", 367., ("vapor",), ((.8,.02,.18),)),
))
def test_water_ethanol_isobutanol_regions(
    region: str, T: float, branches: tuple[str, ...], starts: tuple[tuple[float, ...], ...], evidence: Any,
) -> None:
    names = ("water", "ethanol", "isobutanol")
    parameters = Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=names)
    model = Mixture(parameters)
    labels = ("first", "second", "third")[:len(starts)]
    phases = [eq.Phase(label, kind=branch, composition_guess=guess)
              for label,branch,guess in zip(labels,branches,starts,strict=True)]
    problem = eq.Problem(T=T, P=1e5, feed=eq.Amounts(dict(zip(names, (.8,.02,.18), strict=True))), phases=phases)
    result = eq.solve_equilibrium(model, problem)
    grouped = new_rows("water_ethanol_isobutanol", "regions")
    name, rows = next((name, rows) for name, rows in grouped.items() if rows[0]["region"] == region)
    record_solved(evidence, name, result, labels, rows)
    assert all(amount > 0. for amount in result.amounts)
    xs = [result.phase_mole_fractions(i) for i in range(len(starts))]
    assert all(math.dist(a,b) > .01 for i,a in enumerate(xs) for b in xs[:i])
    fugacity_closure(evidence, name, model, result, branches, 1e-10)
    report = eq.stability_test(eq.compile_problem(model, problem), result)
    evidence.observe(f"{name}/stability", descent=report.descent, trials=[t.quantities for t in report.trials])
    assert report.no_descent_in_trial_set, report.message


def _admitted_lv(state: eq.EquilibriumResult, pressure: float) -> bool:
    declaration = state.declaration
    rho, rows = state.molar_densities, state.classified_residuals
    return (state.success and state.pressure == pressure and state.temperature is not None
            and declaration is not None and [p.kind for p in declaration.phases] == [eq.PhaseKind.Liquid, eq.PhaseKind.Vapor]
            and len(rho) == 2 and rho[0] > rho[1] and len(state.mole_fractions) == 4
            and all(math.isfinite(v) and v > 0 for v in [state.temperature, *rho, *state.mole_fractions])
            and bool(rows) and all(abs(r) <= 1e-10 for r in rows))


@pytest.mark.release
def test_unseeded_ethanol_water_isobar_matches_bubble_temperatures(evidence: Any) -> None:
    model, pressure = gross(), 101325.
    options = eq.DiagramOptions(max_searches=1, max_branches=2)
    options.line.arc.max_steps = 500
    options.line.arc.maximum_step = .1
    section = eq.binary_phase_diagram(model, P=pressure, options=options)
    pure = [p.component for p in section.pure if p.result is not None and p.result.central.success]
    evidence.observe("isobar", pure=pure, pure_failures=[p.failure for p in section.pure],
                     exhausted=section.exhausted, failures=section.failures,
                     points=[(str(p.kind), p.failure, p.result.to_dict() if p.result else None) for p in section.points])
    failures = []
    if section.exhausted is not None or section.failures or sorted(pure) != [0, 1]:
        failures.append("isobar")
    endpoints = []
    for i, branch in enumerate(section.branches):
        key, path = f"isobar/{i}", branch.trace
        if not path:
            failures.append(key + "/missing")
            continue
        states = path.states
        evidence.observe(key, stop=str(path.stop), message=path.message, retries=path.retries,
                         rejected=[r.to_dict() for r in path.rejected], turns=[str(t) for t in path.turns],
                         attempts=[str(a) for a in path.attempt_log], duplicate=branch.duplicate_of, incident=branch.incident)
        if (not states or path.stop != eq.ContinuationStop.left_domain or path.monitor.scans
                or branch.duplicate_of is not None or branch.incident is not None):
            failures.append(key + "/trace")
        gaps = []
        for j, state in enumerate(states):
            node = f"{key}/{j}"
            evidence.observe(node, **state.to_dict())
            if not _admitted_lv(state, pressure):
                failures.append(node + "/trace")
            x, y = state.phase_mole_fractions(0), state.phase_mole_fractions(1)
            gaps.append(y[0] - x[0])
            problem = eq.Problem(P=pressure, T=eq.Free(value(state.temperature) * 1.00001),
                                 feed=eq.Amounts(dict(zip(model.component_ids, x, strict=True))),
                                 phases=[eq.Phase("L", kind="liquid"),
                                         eq.Phase("V", kind="vapor", amount=eq.Pinned(0.), composition_guess=y)])
            cell = eq.solve_equilibrium(model, problem)
            evidence.observe(node + "/bubble", **cell.to_dict())
            if not (_admitted_lv(cell, pressure) and cell.requested_tolerance_met):
                failures.append(node + "/bubble")
                continue
            left = [value(state.temperature), *y]
            right = [value(cell.temperature), *cell.phase_mole_fractions(1)]
            if all(math.isclose(a, b, rel_tol=1e-10) for a, b in zip(left, right, strict=True)):
                continue
            compiled = eq.compile_problem(model, problem)
            coordinates = list(state.coordinates)
            del coordinates[compiled.primal_size]  # Drop the released lever, retaining free T and the multipliers.
            trace = compiled.numerical_estimates(coordinates, left[0], pressure, state.amounts, state.mole_fractions,
                                                state.molar_densities, state.packing_fractions)
            direct = estimates(compiled, cell)
            if trace.cause or direct.cause or len(trace.composition) != 4 or len(direct.composition) != 4:
                evidence.observe(node + "/unavailable", causes=[trace.cause, direct.cause])
                failures.append(node + "/unavailable")
                continue
            for k, (a, b) in enumerate(zip(left, right, strict=True)):
                limit = 1e-10 * max(abs(a), abs(b))
                if abs(a - b) <= limit:
                    continue
                u, v = [(e.temperature if k == 0 else e.composition[k + 1]) for e in (trace, direct)]
                evidence.compare(f"{node}/paired/{k}", a, b, errors=[u.absolute, v.absolute], limit=limit,
                                 resolved=[u.resolved, v.resolved], causes=[u.cause, v.cause])
                if not (u.available and v.available and u.resolved and v.resolved and max(u.absolute, v.absolute) > limit
                        and math.isfinite(u.absolute + v.absolute) and abs(a - b) <= u.absolute + v.absolute):
                    failures.append(f"{node}/paired/{k}")
        if not gaps or not min(gaps) < 0 < max(gaps):
            failures.append(key + "/crossing")
        if states:
            endpoints.append((states[0].phase_mole_fractions(0)[0], states[-1].phase_mole_fractions(0)[0]))
    lo = options.line.floor
    expected = [(lo, 1. - lo), (1. - lo, lo)]
    if sorted(endpoints) != [pytest.approx(pair, rel=1e-10, abs=0.) for pair in expected]:
        failures.append(f"endpoints {endpoints}")
    assert not failures, failures
