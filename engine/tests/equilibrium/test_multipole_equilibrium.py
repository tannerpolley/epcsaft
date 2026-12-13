"""#466 A8. Gross CO2/N2 code identity and a manufactured nitrogen dipole.

Continuation on the declared liquid/bubble branch checks the model and its
sensitivities. No global stability or experimental multi-QQ accuracy claim.
"""
import csv
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters
from epcsaft.equilibrium import (
    Amounts, EquilibriumResult, Free, Phase, Pinned, Problem, SolvedStateActionDirection, SolvedStateActionRequest,
    SolvedStateObservable, SolvedStateObservableKind as Kind, compile_problem, solve_equilibrium, solved_state_actions,
)
from tests.eos.test_multipole_mixtures import DD, DQ, GROSS, QQ, REFERENCE, gross, isolated, select
from tests.eos.test_quadrupolar import _rows


def bubble(model: Mixture, t: float, pressure: float, y: float, x: float = .05) -> tuple[Problem, EquilibriumResult]:
    problem = Problem(phases=[Phase("L", kind="liquid", composition_guess=[1-x, x]),
                              Phase("V", kind="vapor", amount=Pinned(0.), composition_guess=[1-y, y])],
                      T=t, P=Free(pressure), feed=Amounts({GROSS[0]: 1-x, GROSS[1]: x}), row_tolerance=1e-12)
    result = solve_equilibrium(model, problem)
    assert result.success and result.pressure is not None, result.message
    assert result.molar_densities[0] > result.molar_densities[1] > 0
    assert result.phase_mole_fractions(1)[1] > x
    assert result.amounts == pytest.approx([1., 0.], abs=1e-10, rel=0)
    assert result.phase_mole_fractions(0) == pytest.approx([1-x, x], abs=1e-10, rel=0)
    phases = [model.state(t, rho=rho, x=result.phase_mole_fractions(i)) for i, rho in enumerate(result.molar_densities)]
    for state in phases:
        assert state.pressure_density_derivative > 0
        assert state.pressure == pytest.approx(result.pressure, rel=1e-10, abs=0)
    liquid, vapor = (s.fugacity for s in phases)
    assert liquid is not None and vapor is not None
    assert liquid == pytest.approx(vapor, rel=1e-10, abs=0)
    return problem, result


@pytest.mark.parametrize("row", _rows("clapeyron-bubble-rows.csv"))
def test_manufactured_bubble_continuation(row: dict[str, str], evidence: Any) -> None:
    t = float(row["T_K"])
    anchor, y0 = float(row["p_bubble_clapeyron_Pa"]), float(row["y_nitrogen_clapeyron"])
    p, y = anchor, y0
    for mu in (0., .15, .30):
        doc = gross(mu)
        model = Mixture(Parameters.from_mapping(doc, components=GROSS))
        problem, result = bubble(model, t, p, y)
        assert result.pressure is not None
        p, y = result.pressure, result.phase_mole_fractions(1)[1]
        if mu == 0:
            assert p == pytest.approx(anchor, rel=1e-9)
            assert y == pytest.approx(y0, rel=1e-9)
        evidence.observe(f"multipole/bubble/{t}/{mu}", pressure_Pa=p, y_nitrogen=y,
                         liquid_density=result.molar_densities[0], vapor_density=result.molar_densities[1])
    assert abs(p - anchor) > 1e-9 * anchor and abs(y - y0) > 1e-9 * y0
    with REFERENCE.open() as stream:
        rows = {r["case"]: r for r in csv.DictReader(stream) if float(r["T_K"]) == t}
    for i, name in enumerate(("liquid", "vapor")):
        x, rho = result.phase_mole_fractions(i), result.molar_densities[i]
        reference = rows[name]
        assert x == pytest.approx(list(map(float, reference["x"].split())), rel=1e-10, abs=0)
        assert rho == pytest.approx(float(reference["rho_mol_m3"]), rel=1e-10)
        dq = isolated(doc, t, rho, x)
        evidence.compare(f"dq35/{name}/{t}", dq, float(reference["F"]))
        assert dq == pytest.approx(float(reference["F"]), rel=1e-10, abs=0)

    # Isolate DQ removal at the returned phases holding DD and QQ fixed (separating DQ from the smaller DD shift).
    models_iso = {fam: Mixture(Parameters.from_mapping(select(doc, fam), components=GROSS)) for fam in (DQ, DD, QQ, "none")}
    states_iso = {fam: [m.state(t, rho=result.molar_densities[i], x=result.phase_mole_fractions(i)) for i in (0, 1)]
                  for fam, m in models_iso.items()}
    dp_dq_liq = (states_iso[DQ][0].pressure - states_iso[DD][0].pressure
                 - states_iso[QQ][0].pressure + states_iso["none"][0].pressure)
    dp_dd_liq = states_iso[DD][0].pressure - states_iso["none"][0].pressure
    assert abs(dp_dq_liq) > 1e-3 * p and abs(dp_dq_liq) > 10. * abs(dp_dd_liq)
    # Isolated DQ chemical-potential / log-fugacity equilibrium-row residual between liquid and vapor.
    dlnphi_dq = [
        (states_iso[DQ][0].log_fugacity_coefficient[j] - states_iso[DQ][1].log_fugacity_coefficient[j])
        - (states_iso[DD][0].log_fugacity_coefficient[j] - states_iso[DD][1].log_fugacity_coefficient[j])
        - (states_iso[QQ][0].log_fugacity_coefficient[j] - states_iso[QQ][1].log_fugacity_coefficient[j])
        + (states_iso["none"][0].log_fugacity_coefficient[j] - states_iso["none"][1].log_fugacity_coefficient[j])
        for j in (0, 1)
    ]
    assert max(abs(v) for v in dlnphi_dq) > 1e-3
    evidence.observe(f"multipole/dq_isolation/{t}", dp_dq_liq_Pa=dp_dq_liq, dp_dd_liq_Pa=dp_dd_liq, dlnphi_dq=dlnphi_dq)

    observables = [SolvedStateObservable(Kind.Pressure), SolvedStateObservable(Kind.PhaseMoleFraction, 1, 1)]
    direction = SolvedStateActionDirection(0., 0., [-1., 1.], [])
    compiled = compile_problem(model, problem)
    # F5/F10 native Jacobian check includes the propagated row evaluation floor.
    checks = compiled.jacobian_difference(result.coordinates, 1e-6, 1e-6, 10.)
    assert {check.status for check in checks} == {"passed"}

    def response(spec: Problem, solved: EquilibriumResult, order: int) -> list[float]:
        request = SolvedStateActionRequest(observables, [direction]*order)
        batch = solved_state_actions(compile_problem(model, spec), solved, request)
        assert all(r.action is not None for r in batch.results)
        return [r.action for r in batch.results if r.action is not None]

    def neighbor(shift: float) -> list[float]:
        spec, solved = bubble(model, t, p, y, .05 + shift)
        assert solved.pressure is not None
        return [solved.pressure, solved.phase_mole_fractions(1)[1], *response(spec, solved, 1)]

    estimates = []
    for h in (.001, .0005, .00025):
        estimates.append([(a-b)/(2*h) for a, b in zip(neighbor(h), neighbor(-h), strict=True)])
    exact = response(problem, result, 1) + response(problem, result, 2)
    evidence.observe(f"multipole/solved/{t}", actions=exact, differences=estimates)
    for value, a, b, c in zip(exact, *estimates, strict=True):
        coarse, fine = (4*b-a)/3, (4*c-b)/3
        assert math.isfinite(value) and abs(coarse - fine) < 1e-7 * abs(fine)
        assert value == pytest.approx(fine, rel=1e-7, abs=0)
