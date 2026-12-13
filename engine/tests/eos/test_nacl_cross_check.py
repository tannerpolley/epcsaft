"""NaCl cross-check at the retained salt and screening conventions."""
import math
from collections import defaultdict
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, PressureActionDirection, PropertyObservable, equilibrium as eq
from tests.equilibrium.test_neutral_coexistence import CROSS, INPUTS, REQUESTS, SCRIPTS, package_rows
from tests.native_inputs import same
from tests.packets import PUBLIC_ARCHIVE

pytestmark = pytest.mark.skipif(PUBLIC_ARCHIVE, reason="Held inputs are excluded from the public source archive")


def nacl_state(case: str) -> tuple[Any, Any, tuple[float, ...], float, float, float]:
    request = REQUESTS[case]
    model, _, reference, _ = SCRIPTS["prepare"](INPUTS, request)
    m = request["m"]
    water_mass = model.parameters.molar_masses[0]
    x = tuple(y / (1. + 2. * m * water_mass) for y in (1., m * water_mass, m * water_mass))
    return model, reference, x, request["T"], request["P"], m


def compare_retained_nacl(evidence: Any, row: dict[str, str], value: float | None) -> None:
    quantity = row["quantity"]
    rtol, atol = (1e-8, 0.) if quantity in ("rho", "pressure") else (0., 1e-5)
    retained = float(row["value"])
    historical = float(row["engine_reference"])
    allowance = max(atol, rtol * max(abs(retained), abs(historical)))
    key = f'{row["id"]}/{row["package"]}/{row["phase"]}/{quantity}'
    if row["use"] == "gate":
        assert math.isfinite(retained) and math.isfinite(historical)
        assert abs(retained - historical) <= allowance, row
        same(evidence, key, value, retained, atol, rtol)
    else:
        evidence.observe(key, model=value, reference=retained, family_limit=allowance)


def test_retained_nacl_liquid_properties(evidence: Any) -> None:
    grouped = defaultdict(list)
    for row in package_rows(CROSS / "results", "nacl-activity"):
        grouped[row["id"]].append(row)
    for case, rows in grouped.items():
        model, reference, x, T, P, m = nacl_state(case)
        activity = reference.activity(m)
        values = {"rho": model.state(T, P=P, x=x, phase="liquid").molar_density,
                  "ln_gamma": math.log(activity.mean_ionic_molality_scale), "phi": activity.osmotic_coefficient}
        for row in rows:
            compare_retained_nacl(evidence, row, values[row["quantity"]])


def test_nacl_solvent_activity_at_vapor_incipience(evidence: Any) -> None:
    clapeyron = package_rows(CROSS / "results", "nacl-activity")
    bubbles = package_rows(CROSS / "results", "nacl-bubble")
    for case in ("C3-sigma-0.1", "C3-sigma-1"):
        model, reference, x, T, P, m = nacl_state(case)
        problem = eq.bubble_point(T=T, liquid=eq.Phase("L", kind="liquid"),
                                  feed=eq.MoleFractions(dict(zip(model.component_ids, x, strict=True))))
        problem.P = eq.Free(3150.)
        criterion = 1e-10
        problem.row_tolerance = criterion
        result = eq.solve_equilibrium(model, problem)
        assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
        assert result.pressure is not None and result.amounts[1] == 0.
        assert result.phase_mole_fractions(1) == [1., 0., 0.]
        assert result.molar_densities[0] > result.molar_densities[1]
        bubble_pressure = result.pressure
        values = {"liquid+vapor": bubble_pressure, "liquid": result.molar_densities[0],
                  "vapor": result.molar_densities[1]}
        rows = [row for row in bubbles if row["id"] == case]
        assert {row["phase"] for row in rows if row["use"] == "gate"} == set(values)
        for row in rows:
            compare_retained_nacl(evidence, row, values[row["phase"]])
        logs = []
        for composition, branch in ((x, "liquid"), ((1., 0., 0.), "vapor"), ((1., 0., 0.), "liquid")):
            state = model.state(T, P=bubble_pressure, x=composition, phase=branch)
            assert state.log_fugacity_coefficient is not None and state.log_fugacity_coefficient[0] is not None
            logs.append(math.log(composition[0]) + state.log_fugacity_coefficient[0])
        liquid, vapor, pure_liquid = logs
        same(evidence, f"{case}/bubble/log-fugacity", liquid, vapor, criterion, 0., pressure=bubble_pressure)
        activity = model.reference(T, bubble_pressure, solvent_fractions=(1., 0., 0.)).solvent_activity(x=x)
        same(evidence, f"{case}/bubble/water-activity", activity.solvent_activity, math.exp(liquid - pure_liquid),
             0., 1e-10, pressure=bubble_pressure)
        phi = next(float(row["value"]) for row in clapeyron
                   if row["id"] == case and row["package"] == "Clapeyron" and row["quantity"] == "phi")
        scale = 2. * m * model.parameters.molar_masses[0]
        at_reference = reference.solvent_activity(x=x)
        same(evidence, f"{case}/100-kPa/log-water-activity", math.log(at_reference.solvent_activity),
             -scale * phi, scale * 1e-5, 0., pressure=P)


def test_nacl_gibbs_helmholtz_and_isobaric_heat_capacity(evidence: Any) -> None:
    model, _, x, T, P, _ = nacl_state("C3-sigma-1")
    state = model.state(T, P=P, x=x, phase="liquid")
    actions = model.pressure_actions(
        T, P, x=x, phase="liquid", anchor=state,
        observables=[PropertyObservable.LogFugacityCoefficient, PropertyObservable.ResidualEnthalpy],
        directions=[PressureActionDirection(temperature=1., composition=[0.] * len(x))],
    )
    *log_phi, h = actions.results
    assert all(row.action is not None for row in log_phi)
    slope = math.fsum(y * row.action for y, row in zip(x, log_phi, strict=True) if row.action is not None)
    same(evidence, "nacl/residual-gibbs-helmholtz", state.residual_enthalpy, -(R * T**2) * slope, 0., 1e-10)
    assert state.residual_isobaric_heat_capacity is not None
    same(evidence, "nacl/residual-isobaric-heat-capacity", h.action, state.residual_isobaric_heat_capacity, 0., 1e-10)
