"""Charged liquid stability and two liquids at vapor incipience."""
import math
from dataclasses import replace
from typing import Any

import pytest

from epcsaft import Mixture, equilibrium as eq
from tests.equilibrium.test_neutral_coexistence import CASES, SOLVED, package_rows, record_solved
from tests.equilibrium.test_prescribed_liquid_composition import FEED, P, PHASES, ROW, SPECIES, T, flash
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
