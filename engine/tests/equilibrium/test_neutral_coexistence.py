"""Neutral coexistence at the parameters of retained independent package rows."""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from runpy import run_path
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, Pure
from epcsaft import equilibrium as eq
from tests.native_inputs import same
from tests.packets import PUBLIC_ARCHIVE, parameters_json

CASES = Path(__file__).resolve().parents[1] / "cases"
CROSS = CASES / "competitor-cross-check"
INPUTS = json.loads((CROSS / "inputs/cases.json").read_text())
if not PUBLIC_ARCHIVE:
    INPUTS["models"]["C3"] = json.loads((CROSS / "inputs/held-2014.json").read_text())
REQUESTS = {request["id"]: request for request in INPUTS["requests"]}
SCRIPTS = run_path(str(CROSS / "scripts/gross_sadowski.py"))
SOLVED = 1e-8


def package_rows(directory: Path, suffix: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in sorted(directory.glob(f"*-{suffix}-rows.csv")):
        with path.open() as handle:
            rows.extend(csv.DictReader(handle))
    assert rows, suffix
    return rows


def cross_model(case: str, components: tuple[str, ...] | None = None, *,
                inputs: dict[str, Any] = INPUTS, **kwargs: Any) -> Mixture | Pure:
    spec = inputs["models"][case]
    names = components or tuple(c["id"] for c in spec["components"])
    document = SCRIPTS["document"](spec, {"case": case})
    parameters = Parameters.from_mapping(document, components=names)
    return (Pure if len(names) == 1 else Mixture)(parameters, **kwargs)


def fugacity_closure(
    evidence: Any, name: str, model: Mixture | Pure, result: eq.EquilibriumResult,
    branches: tuple[str, ...], criterion: float,
) -> None:
    assert result.temperature is not None and result.pressure is not None
    xs = [result.phase_mole_fractions(i) for i in range(len(branches))]
    densities = result.molar_densities
    fugacity = []
    for i, (branch, x, density) in enumerate(zip(branches, xs, densities, strict=True)):
        state = model.state(result.temperature, P=result.pressure, x=x, phase=branch)
        same(evidence, f"{name}/{i}/{branch}/density-root", density, state.molar_density, 0., SOLVED)
        assert state.log_fugacity_coefficient is not None
        log_f = []
        for fraction, lnphi in zip(x, state.log_fugacity_coefficient, strict=True):
            assert lnphi is not None
            log_f.append(math.log(fraction) + lnphi)
        fugacity.append(log_f)
    for i, (left, right) in enumerate(zip(fugacity, fugacity[1:]), 1):
        for component, (a, b) in enumerate(zip(left, right, strict=True)):
            same(evidence, f"{name}/ln-fugacity/{i}/{component}", a-b, 0., criterion, 0.)


def record_solved(
    evidence: Any, case: str, result: eq.EquilibriumResult, labels: tuple[str, ...],
    rows: list[dict[str, str]],
) -> None:
    assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
    assert len(labels) == len(result.amounts)
    expected = {(label, quantity, component) for label in labels
                for quantity, component in [("rho", ""), *(("x", str(i)) for i in range(len(result.phase_mole_fractions(0))))]}
    by_package = defaultdict(set)
    for row in rows:
        if row["use"] == "gate":
            by_package[row["package"]].add((row["phase"], row["quantity"], row["component"]))
    assert any(expected <= covered for covered in by_package.values()), (case, by_package)
    for row in rows:
        phase = labels.index(row["phase"])
        quantity = row["quantity"]
        value: float | None
        if quantity == "x":
            value = result.phase_mole_fractions(phase)[int(row["component"])]
        elif quantity == "rho":
            value = result.molar_densities[phase]
        else:
            assert quantity == "pressure", row
            value = result.pressure
        key = f'{case}/{row["package"]}/{row["phase"]}/{quantity}/{row["component"]}'
        reference = float(row["value"])
        if row["use"] == "gate":
            same(evidence, key, value, reference, 0., SOLVED)
        else:
            evidence.observe(key, model=value, reference=reference, family_limit=SOLVED)


@pytest.mark.parametrize("case", ("C1-300", "C2-0.5", "C4-298.15", "C4-323.15", "C5-300"))
def test_retained_neutral_coexistence(case: str, evidence: Any) -> None:
    request = REQUESTS[case]
    model, problem, *_ = SCRIPTS["prepare"](INPUTS, request, declare_only=True)
    result = eq.solve_equilibrium(model, problem)
    ll = request["operation"] == "lle"
    branches = ("liquid", "liquid") if ll else ("liquid", "vapor")
    labels = ("water-rich", "water-poor") if ll else branches
    rows = [r for r in package_rows(CROSS / "results", "retained-coexistence") if r["id"] == case]
    assert {r["phase"] for r in rows} == set(labels)
    record_solved(evidence, case, result, labels, rows)
    if ll:
        assert result.phase_mole_fractions(0)[0] > result.phase_mole_fractions(1)[0]
    else:
        assert result.molar_densities[0] > result.molar_densities[1]
    fugacity_closure(evidence, case, model, result, branches, 1e-10)


@pytest.mark.parametrize("case", ("C1", "C2", "C4"))
def test_retained_neutral_fixed_states(case: str, evidence: Any) -> None:
    grouped = defaultdict(list)
    for row in package_rows(CROSS / "results", "retained-fixed"):
        if REQUESTS[row["id"]]["case"] == case:
            grouped[row["id"]].append(row)
    assert grouped
    model = cross_model(case)
    for name, rows in grouped.items():
        q = REQUESTS[name]
        state = model.state(q["T"], rho=q["rho"], x=q["x"])
        for row in rows:
            quantity = row["quantity"]
            if quantity == "lnphi":
                coeff = state.log_fugacity_coefficient
                value = None if coeff is None else coeff[int(row["component"])]
            elif quantity == "Z":
                value = state.compressibility_factor
            else:
                assert quantity == "ar", row
                value = state.residual_helmholtz
            key = f'{name}/{row["package"]}/{quantity}/{row["component"]}'
            reference = float(row["value"]) if row["value"] else None
            if row["use"] == "gate":
                assert reference is not None
                # #372 admits retained rows on their raw absolute difference.
                assert abs(reference - float(row["engine_reference"])) <= 1e-10, row
                same(evidence, key, value, reference, 0., 1e-10)
            else:
                evidence.observe(key, model=value, reference=reference, family_limit=1e-10)


def test_methane_ethane_tp_flash(evidence: Any) -> None:
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3),
                                         components=("methane", "ethane")))
    rows = package_rows(CASES / "2001-gross/results", "tp-flash")
    state = eq.solve_equilibrium(model, eq.Problem(T=180., P=1e6, row_tolerance=1e-12,
        phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")],
        feed=eq.Amounts({"methane": .5, "ethane": .5})))
    assert state.success and state.requested_tolerance_met, (state.message, state.classified_residuals)
    assert state.phase_mole_fractions(0)[0] < .5 < state.phase_mole_fractions(1)[0]
    for row in rows:
        for quantity, value in (
            ("liquid_methane", state.phase_mole_fractions(0)[0]),
            ("vapor_methane", state.phase_mole_fractions(1)[0]),
            ("beta_vapor", state.amounts[1]),
            ("rho_liquid_mol_m3", state.molar_densities[0]),
            ("rho_vapor_mol_m3", state.molar_densities[1]),
        ):
            if row[quantity]:
                same(evidence, f'methane-ethane/{row["package"]}/{quantity}', value, float(row[quantity]), 0., SOLVED)
    fugacity_closure(evidence, "methane-ethane", model, state, ("liquid", "vapor"), 1e-10)


def stability(model: Mixture, T: float, P: float, feed: tuple[float, ...]) -> Any:
    problem = eq.Problem(T=T, P=P, feed=eq.Amounts(dict(zip(model.component_ids, feed, strict=True))),
                         phases=[eq.Phase("L", kind="liquid")])
    result = eq.solve_equilibrium(model, problem)
    assert result.success, (result.message, result.classified_residuals)
    return eq.stability_test(eq.compile_problem(model, problem), result)


@pytest.mark.parametrize("inside", (False, True))
def test_water_pentanol_descent_inside_miscibility_gap(inside: bool, evidence: Any) -> None:
    rows = package_rows(CROSS / "results", "retained-coexistence")
    lean, rich = (float(next(row["value"] for row in rows
                            if row["id"] == "C4-298.15" and row["package"] == "FeOs"
                            and row["phase"] == phase and row["quantity"] == "x" and row["component"] == "0"))
                  for phase in ("water-poor", "water-rich"))
    x = (lean + rich) / 2 if inside else lean - 0.1
    report = stability(cross_model("C4"), 298.15, 101300., (x, 1-x))
    evidence.observe("water-pentanol/stability", x_water=x, tie_line=[lean, rich],
                     descent=report.descent, trials=[t.quantities for t in report.trials])
    if inside:
        assert report.witnesses, report.message
    else:
        assert report.no_descent_in_trial_set, report.message


@pytest.mark.parametrize("with_calorics", [False, True])
def test_pure_coexistence_enthalpy_gap(with_calorics: bool, evidence: Any) -> None:
    from epcsaft import IdealCorrelation, IdealInterval, IdealPolynomial, StatePoint, ThermochemistryRecord

    p = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",))
    record = None
    if with_calorics:
        curve = IdealCorrelation(IdealPolynomial([35.0], 150.0, 1200.0, 90.0), 1e5)
        record = ThermochemistryRecord(1e5, [[IdealInterval(100.0, 200.0, True, True, curve)]])
    model = Pure(p, thermochemistry=record)
    t = 150.0
    compiled = eq.compile_problem(model, model.saturation(t))
    result = compiled.solve_saturation()
    assert result.success and result.requested_tolerance_met
    gap = result.coexistence_enthalpy_gap(compiled, 0, 1)
    slope = eq.derivative(model, result, "Pressure", "temperature_k", compiled=compiled)
    assert slope.status == eq.SolvedStateActionStatus.Available and slope.action is not None
    rho_l, rho_v = result.molar_densities
    oracle = t * (1.0 / rho_v - 1.0 / rho_l) * slope.action
    key = f"coexistence/CH4/{with_calorics}"
    same(evidence, key + "/Clausius-Clapeyron", gap.value, oracle, 1e-12, 1e-10,
         T_K=t, P_Pa=result.pressure, slope_Pa_per_K=slope.action, densities=result.molar_densities)
    assert gap.quantity == "enthalpy of vaporization" and gap.unit == "J/mol"
    assert gap.liquid_composition == gap.vapor_composition == [1.0]
    point = StatePoint(model, temperature=t, phaseFraction=0.0)
    same(evidence, key + "/state-point", point.delta_h_vap, oracle, 1e-12, 1e-10)
    same(evidence, key + "/mass", point.read("delta_h_vap", basis="mass"), oracle / p.molar_masses[0], 1e-12, 1e-10)
    assert (point.phase("V").enthalpy is not None) == with_calorics


def test_mixture_coexistence_phase_enthalpy_difference(evidence: Any) -> None:
    from epcsaft import StatePoint, ThermochemistryPacket
    from tests.packets import PACKETS

    p = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"))
    thermochemistry = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-ideal-gas/1/parameters/nasa9-records.json")
    # Use regular VLE above the packet's lower temperature.
    model = Mixture(p, thermochemistry=thermochemistry.select(p.component_ids))
    point = StatePoint(model, temperature=250.0, pressure=3.75e6, phase=("Liquid", "Vapor"), fraction=(0.3, 0.7))
    liquid, vapor = (point.phase(label) for label in point.phaseLabels)
    for basis, unit in (("Mole", "J/mol"), ("Mass", "J/kg")):
        h_l, h_v = (phase.read("enthalpy", basis=basis) for phase in (liquid, vapor))
        gap = point.coexistence_enthalpy_gap(liquid="L", vapor="V", basis=basis)
        assert gap.quantity == "phase enthalpy difference" and gap.unit == unit
        assert tuple(gap.liquid_composition) == liquid.fraction and tuple(gap.vapor_composition) == vapor.fraction
        assert gap.liquid_composition != gap.vapor_composition
        assert gap.temperature == point.temperature and gap.pressure == point.pressure
        same(evidence, f"coexistence/CH4-C2H6/{basis}", gap.value, h_v - h_l, 1e-12, 1e-10,
             liquid_composition=gap.liquid_composition, vapor_composition=gap.vapor_composition,
             liquid_enthalpy=h_l, vapor_enthalpy=h_v)
        assert point.read("delta_h_vap", basis=basis) == gap.value


def test_same_composition_binary_gap_cancels_ideal_enthalpy(evidence: Any) -> None:
    from tests.native_inputs import ETHANE, parameters

    p = parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.0)])
    model = Mixture(p)
    problem = eq.bubble_point(liquid=eq.Phase("L", kind="liquid"), T=260.0,
                              feed=eq.Amounts({"s0": 0.25, "s1": 0.75}))
    compiled = eq.compile_problem(model, problem)
    result = compiled.solve()
    assert result.success and result.requested_tolerance_met
    x_l, x_v = result.mole_fractions[:2], result.mole_fractions[2:]
    assert x_l == pytest.approx(x_v, rel=0.0, abs=1e-12)
    rho_l, rho_v = result.molar_densities
    pure = Pure(parameters((ETHANE,)))
    h_l, h_v = (pure.state(260.0, rho=rho).residual_enthalpy for rho in (rho_l, rho_v))
    for mass in (False, True):
        gap = result.coexistence_enthalpy_gap(compiled, 0, 1, mass=mass)
        assert gap.quantity == "phase enthalpy difference"
        same(evidence, f"coexistence/identical-ethane/{gap.unit}", gap.value,
             (h_v - h_l) / (p.molar_masses[0] if mass else 1.0), 1e-12, 1e-10,
             liquid_composition=x_l, vapor_composition=x_v, residual=max(map(abs, result.classified_residuals)))


def test_coexistence_enthalpy_gap_refusals(evidence: Any) -> None:
    from dataclasses import replace

    from epcsaft import StatePoint, StatePointError

    p = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"))
    model = Mixture(p)
    feed = eq.Amounts({"methane": 0.5, "ethane": 0.5})
    liquid_phase = eq.Phase("L", kind="liquid")
    problem = eq.Problem(T=180.0, P=1e6, feed=feed, phases=[liquid_phase, eq.Phase("V", kind="vapor")])
    compiled = eq.compile_problem(model, problem)
    result = compiled.solve()
    assert result.success
    wrong = eq.compile_problem(model, replace(problem, P=1.1e6))
    coalesced_problem = replace(problem, T=250.0, P=1e5, feed=eq.Amounts({"methane": 0.3, "ethane": 0.7}))
    coalesced_compiled = eq.compile_problem(model, coalesced_problem)
    coalesced = eq.solve_equilibrium(model, coalesced_problem)
    assert coalesced.topology_event == eq.TopologyEvent.PhasesCoalesced
    limited_problem = eq.bubble_point(liquid=liquid_phase, T=180.0, feed=feed)
    limited = eq.solve_equilibrium(model, limited_problem, work_limit=1)
    assert not limited.success and limited.topology_event != eq.TopologyEvent.PhasesCoalesced
    assert limited.declaration is not None
    for state, system, liquid, vapor, cause in (
        (result, compiled, 0, 0, "unpaired phases"),
        (result, wrong, 0, 1, "does not match"),
        (coalesced, coalesced_compiled, 0, 1, "coalesced phases"),
        (limited, eq.compile_problem(model, limited.declaration), 0, 1, "unqualified coexistence"),
        (result, compiled, 0, 1, "missing thermal record"),
    ):
        with pytest.raises(ValueError, match=cause) as e:
            state.coexistence_enthalpy_gap(system, liquid, vapor)
        evidence.observe(f"coexistence/refusal/{cause}", cause=str(e.value))
    single = StatePoint(model, temperature=300.0, pressure=1e5, fraction=(0.5, 0.5), phase="Vapor")
    with pytest.raises(StatePointError, match="unpaired state"):
        _ = single.delta_h_vap


def test_incipient_phase_physical_readback() -> None:
    from dataclasses import replace

    from epcsaft import CaloricBasis, CaloricQuantity, ThermochemistryPacket, planar_interface
    from tests.packets import PACKETS

    p = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"))
    thermal = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-ideal-gas/1/parameters/nasa9-records.json")
    model = Mixture(p, thermochemistry=thermal.select(p.component_ids))
    problem = eq.Problem(T=220., P=eq.Free(2e6), row_tolerance=1e-5, feed=eq.Amounts({"ethane": .5, "methane": .5}),
                         phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.))])
    q = eq.solve_equilibrium(model, problem)
    assert q.success and q.pressure is not None
    compiled = eq.compile_problem(model, problem)
    # Each phase starts with two log fractions. Only the liquid has an amount coordinate.
    raw = q.coordinates
    assert max(abs(sum(map(math.exp, raw[i:i+2])) - 1.) for i in (0, 4)) > 1e-12
    pressures = q.phase_pressures
    assert len(pressures) == len(q.phase_pressure_closures) == 2
    for i in range(2):
        x = q.phase_mole_fractions(i)
        assert x == q.mole_fractions[2*i:2*i+2]
        assert abs(sum(x) - 1.) <= len(x) * math.ulp(1.)
        state = model.state(220., rho=q.molar_densities[i], x=x)
        assert pressures[i] == pytest.approx(state.pressure, rel=1e-10)
    assert len(q.identified_phase_states(compiled)) == 2
    h = q.phase_caloric(compiled, 1, CaloricQuantity.Enthalpy, CaloricBasis.Declared)
    assert math.isfinite(h) and math.isfinite(q.coexistence_enthalpy_gap(compiled, 0, 1).value)
    eq.reaction_activities(model, q)
    assert eq.stability_test(compiled, q).parent_coordinates
    assert q.to_dict()
    with pytest.raises(ValueError, match="missing component influence"):
        planar_interface(model, q, phases=(0, 1))
    restart = replace(problem, T=eq.Free(220.), P=q.pressure)
    assert eq.solve_equilibrium(model, restart, start=q).success
    assert q.coordinates == raw
