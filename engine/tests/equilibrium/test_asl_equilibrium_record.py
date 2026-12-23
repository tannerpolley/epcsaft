"""The ASL equilibrium record on the engine/README.md water/isobutanol record (298.15 K, 1e5 Pa, feed (0.7, 0.3) mol) with
k_ij(isobutanol, water) and isobutanol eps/k active, q = (T, P, u_water, u_isobutanol, k_ij, eps/k). F1: values and exact actions
agree with the direct Engine at the equilibrium row tolerance. F2: the
columns match central differences (verification only). F3: two temperatures recover theta* through Ipopt. F4: where the
liquids merge the callback names the cause, and the next calls recover. M1-M3 repeat F1-F3 on a declared vapor-liquid
pair: the packet-3 MEA/CO2/water flash (charged, reacting liquid; neutral vapor support) at 318.15 K and 5918.5286 Pa.
R1-R3 move T and P on the reference MEA declaration, whose ln K(T) laws, reaction references, neutral reference and model
thermochemistry the record carries. E1-E4 check its system enthalpy callback: the direct Engine, central differences, an
adiabatic flash through Ipopt, and the record without thermochemistry."""
from __future__ import annotations

import dataclasses
import functools
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from pyomo.environ import ConcreteModel, Constraint, ExternalFunction, Var, check_optimal_termination, value  # type: ignore[import-untyped]

from epcsaft import GAS_CONSTANT_J_PER_MOL_K, Mixture, ParameterError, Parameters, regression
from epcsaft import equilibrium as eq
from tests.equilibrium.test_declared_starts import _mea_flash
from tests.native_inputs import (
    HALITE_PARAMETERS, HALITE_SPECIES, MEA, MEA_REACTIONS, halite_in_water, held, mea_mapping,
    nominally_unloaded_mea, water_isobutanol, water_isobutanol_problem,
)
from tests.packets import parameters_json

G0, G1, TP0 = (0.7, 0.3), (0.7, 0.285), (298.15, 1.0e5)
THETA0, THETA_STAR, THETA_MERGED = (-0.0071, 257.13), (-0.0021, 258.13), (-0.0371, 257.13)
OPTIONS = eq.Continuation(initial_step=0.05, minimum_step=1e-3, max_steps=200, max_retries_per_step=5)
FUNCTION, ENTHALPY, SOLID = "epcsaft_equilibrium_phase_component_amount", "epcsaft_equilibrium_system_enthalpy", "epcsaft_equilibrium_solid_amount"


def record(model: Mixture, T: float = 298.15, **options: bool) -> str:
    return eq.asl_record(model, water_isobutanol_problem(G0, T), OPTIONS, [0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]], list(G0), 1, 0.1, **options)


def test_asl_warm_start_is_opt_in_for_reactive_lle() -> None:
    model = water_isobutanol()
    frozen = (Path(__file__).parents[1] / "fixtures/asl/equilibrium.v9.txt").read_text(encoding="utf-8")
    assert record(model) == record(model, warm_start=False) == frozen
    with pytest.raises(ValueError, match="warm start requires reactive liquid-liquid equilibrium"):
        record(model, warm_start=True)


def fgh(text: str, q: Any, row: int | None, order: int, components: int = 2, phases: int = 2, fixed: Any = None) -> tuple[float, Any, Any]:
    """Row p*components + c at q, solid s at row phases*components + s, or the system enthalpy for row None; the Hessian
    unpacked from the lower triangle i + j(j+1)/2. `fixed` marks the real arguments ASL passes as constants (dig)."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    solid = row is not None and row >= phases * components
    callback = PropertyExternalFunction(library=str(asl_library()), function=ENTHALPY if row is None else SOLID if solid else FUNCTION)
    strings = [] if row is None else [str(row - phases * components)] if solid else [str(row // components), str(row % components)]
    marks = None if fixed is None else [*fixed, *[False] * (1 + len(strings))]
    v, g, h = callback.evaluate_fgh([*q, text, *strings], fixed=marks, fgh=order)
    n = len(q)
    hessian = np.array([[h[min(i, j) + max(i, j) * (max(i, j) + 1) // 2] for j in range(n)] for i in range(n)]) if order == 2 else None
    return float(v), np.array(g[:n]) if order else None, hessian


def native(model: Mixture, feed: Any, target: eq.Problem | None = None, enthalpy: bool = False, matrix: Any = None,
           reads: list[eq.SolvedStateObservable] | None = None) -> list[list[float]]:
    """Per row: value, first actions, second actions (i <= j, packed order) over (T, P, feed, theta), from solve_equilibrium
    and solved_state_actions; the feed controls move the components by `matrix`, else the first len(feed) components. The
    rows are the phase-component amounts then the solid amounts, or the system enthalpy alone."""
    target = target or water_isobutanol_problem(feed)
    central = eq.solve_equilibrium(model, target)
    compiled = eq.compile_problem(model, target)
    F, S = central.phase_count, len(central.solid_amounts)
    k, n, m = len(feed), len(central.mole_fractions) // F, len(model.active_parameter_values)
    e = np.eye(2 + k + m).tolist()
    d = [eq.SolvedStateActionDirection(c[0], c[1], (np.array(matrix) @ c[2:2 + k]).tolist() if matrix else c[2:2 + k] + [0.0] * (n - k),
                                       c[2 + k:]) for c in e]
    observables = [eq.SolvedStateObservable(eq.SolvedStateObservableKind.SystemEnthalpy)] if enthalpy else [
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseComponentAmount, p, c) for p in range(F) for c in range(n)] + [
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.SolidAmount, s) for s in range(S)]

    if reads is not None:
        observables = reads

    def batch(*directions: Any) -> Any:
        return eq.solved_state_actions(compiled, central, eq.SolvedStateActionRequest(observables, list(directions))).results

    zero = batch(eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * n, [0.0] * m))
    first = [batch(d[i]) for i in range(2 + k + m)]
    second = [batch(d[i], d[j]) for j in range(2 + k + m) for i in range(j + 1)]
    return [[zero[r].value, *(b[r].action for b in first), *(b[r].action for b in second)] for r in range(len(observables))]


def callback_row(text: str, q: Any, row: int | None, components: int = 2, phases: int = 2, fixed: Any = None) -> list[float]:
    v, g, h = fgh(text, q, row, 2, components, phases, fixed)
    return [v, *g, *(h[i, j] for j in range(len(q)) for i in range(j + 1))]


def check_equilibrium_row(got: list[float], want: list[float], context: Any) -> None:
    # Use the equilibrium row criterion on each independently solved row, including its analytic zeros.
    assert got == pytest.approx(want, rel=1e-10, abs=1e-10 * max(map(abs, want))), context


def test_simultaneous_asl_and_python_equilibrium() -> None:
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier

    model = water_isobutanol(active=False)
    problem = water_isobutanol_problem(G1)
    text = record(model)
    fgh(text, [*TP0, *G0], 0, 0)  # Prepare the record before moving the feed.
    reference = eq.solve_equilibrium(model, problem)
    assert reference.success, reference.message
    want = reference.amounts[0] * reference.mole_fractions[0]
    ready = Barrier(2)

    def python_call() -> eq.EquilibriumStartsResult:
        ready.wait(timeout=15)
        return eq.solve_equilibrium_starts(model, problem, [eq.EquilibriumStart()], eq.EquilibriumWorkLimits())

    def asl_call() -> float:
        ready.wait(timeout=15)
        return fgh(text, [*TP0, *G1], 0, 0)[0]

    with ThreadPoolExecutor(2) as pool:
        direct = pool.submit(python_call)
        asl = pool.submit(asl_call)
        result, = direct.result(timeout=30).results
        assert result is not None and result.success and result.requested_tolerance_met
        assert result.amounts[0] * result.mole_fractions[0] == pytest.approx(want, rel=1e-10)
        assert asl.result(timeout=30) == pytest.approx(want, rel=1e-10)


def test_callback_admits_maximum_real_argument_count() -> None:
    text = record(water_isobutanol())
    q = [*TP0, *G0, *THETA0]
    # 2 state coordinates + 64 feed controls + 64 active parameters must reach record validation.
    with pytest.raises(RuntimeError, match="control/observable dimension mismatch"):
        fgh(text, q + [0.0] * (130 - len(q)), 0, 0)
    with pytest.raises(RuntimeError, match="equilibrium callback requires real q and the record"):
        fgh(text, q + [0.0] * (131 - len(q)), 0, 0)


def test_record_equals_direct_engine() -> None:
    """F1: values, gradients and Hessians agree with direct solves at theta0 and theta*, with the same stored value at each order."""
    model, inactive = water_isobutanol(), water_isobutanol(active=False)
    assert model.active_parameter_values == list(THETA0)
    cases = [(record(model), [*TP0, *G0, *THETA0], native(model, G0))]
    cases += [(record(inactive), [*TP0, *G], native(inactive, G)) for G in (G0, G1)]
    cases += [(record(model), [*TP0, *G, *THETA_STAR], native(water_isobutanol(THETA_STAR), G)) for G in (G0, G1)]
    for text, q, want in cases:
        values = [[fgh(text, q, row, order)[0] for row in range(4)] for order in (0, 1)]  # before any Hessian at q
        got = [callback_row(text, q, row) for row in range(4)]
        assert values == [[r[0] for r in got]] * 2
        for row in range(4):
            check_equilibrium_row(got[row], want[row], (q, row))


def test_constant_arguments_keep_the_other_columns() -> None:
    """A1: at a state the callback first enters with arguments marked constant, the value and every first and second
    action among the other arguments agree with the direct Engine, and no entry of a constant argument is written."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    model, pairs = water_isobutanol(active=False), [(i, j) for j in range(4) for i in range(j + 1)]
    for G, fixed in (((0.7, 0.295), [True, True, False, False]), ((0.7, 0.29), [False, False, True, False])):
        callback = PropertyExternalFunction(library=str(asl_library()), function=FUNCTION)
        _, g, h = callback._evaluate([*TP0, *G, record(model), "0", "0"], [*fixed, False, False, False], 2)
        assert {g[i] for i in range(4) if fixed[i]} | {h[i + j * (j + 1) // 2] for i, j in pairs if fixed[i] or fixed[j]} == {0.0}, G
        want = native(model, G)
        keep = [True, *(not f for f in fixed), *(not (fixed[i] or fixed[j]) for i, j in pairs)]
        for row in range(4):
            got = callback_row(record(model), [*TP0, *G], row, fixed=fixed)
            check_equilibrium_row([x for x, k in zip(got, keep, strict=True) if k],
                                  [x for x, k in zip(want[row], keep, strict=True) if k], (G, row))


def test_columns_match_central_differences() -> None:
    """F2, verification only: feed (h 1e-5 mol), k_ij (h 1e-5) and eps/k (h 1e-3 K) at h x {4, 1, 0.25}: every gradient
    entry (tau 1e-6) and every Hessian entry with a parameter (tau 1e-5) meet |D - A| <= tau|A| + 10 eps (|f+| + |f-|)/2h."""
    text, eps, q = record(water_isobutanol()), float(np.finfo(float).eps), np.array([*TP0, *G0, *THETA0])
    exact = [fgh(text, q, row, 2) for row in range(4)]
    for b, h0 in ((2, 1e-5), (3, 1e-5), (4, 1e-5), (5, 1e-3)):
        for h in (4 * h0, h0, 0.25 * h0):
            plus, minus = ([fgh(text, q + s * h * np.eye(6)[b], row, 1) for row in range(4)] for s in (1, -1))
            for row, (_, gradient, hessian) in enumerate(exact):
                pairs = [(gradient[b], plus[row][0], minus[row][0], 1e-6)]
                pairs += [(hessian[a, b], plus[row][1][a], minus[row][1][a], 1e-5) for a in range(2, 6) if b >= 4 or a >= 4]
                for exact_value, fp, fm, tau in pairs:
                    assert abs((fp - fm) / (2 * h) - exact_value) <= tau * abs(exact_value) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (row, b, h)


def test_parameter_estimation_ipopt_round_trip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """F3: the L2 isobutanol amounts at theta* (298.15 K and 348.15 K, feed G0) recover theta* from theta0 through Ipopt;
    the external AMPL Ipopt exits with code 0 on the same problem."""
    from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
    from epcsaft.idaes import asl_library, solve_with_diagnostics
    solver, executable = get_solver(), shutil.which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    if not solver.available(exception_flag=False) or not Path(executable).is_file():
        pytest.skip("Ipopt executable unavailable")
    library = str(asl_library())
    monkeypatch.setenv("AMPLFUNC", library)
    model, targets = water_isobutanol(), (0.002356016921554457, 0.004444355639825189)
    m = ConcreteModel()
    m.theta = Var([0, 1], initialize=dict(enumerate(THETA0)))
    m.amount = ExternalFunction(library=library, function=FUNCTION)
    for k, (T, target) in enumerate(zip((298.15, 348.15), targets, strict=True)):
        m.add_component(f"target_{k}", Constraint(expr=m.amount(T, TP0[1], *G0, m.theta[0], m.theta[1], record(model, T), "1", "1") / target == 1))
    m.write(str(tmp_path / "estimate.nl"), format="nl")
    (tmp_path / "ipopt.opt").write_text("linear_solver mumps\n")
    external = subprocess.run([executable, "estimate.nl", "-AMPL"], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert external.returncode == 0, external.stdout + external.stderr
    assert "Optimal Solution Found" in (tmp_path / "estimate.sol").read_text()
    log = tmp_path / "ipopt.log"
    result = solve_with_diagnostics(solver, m, logfile=log)
    assert "epcsaft_equilibrium failure" not in log.read_text()
    assert check_optimal_termination(result)
    for got, want in zip(m.theta.values(), THETA_STAR, strict=True):
        assert abs(value(got) - want) <= 1e-6 * max(abs(want), 1.0)


def test_merged_liquids_name_the_cause_and_recover() -> None:
    """F4: at k_ij -0.0371 the liquids merge, so the direct solve and the parameter leg fail and the value-only call is NaN
    with the named cause. The next calls at theta* and theta0 recover their reference rows."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    model = water_isobutanol()
    text = record(model)
    star, start = [callback_row(text, [*TP0, *G0, *THETA_STAR], row) for row in range(4)], native(model, G0)
    callback = PropertyExternalFunction(library=str(asl_library()), function=FUNCTION)
    with pytest.raises(RuntimeError) as failure:
        callback.evaluate([*TP0, *G0, *THETA_MERGED, text, "1", "1"])
    assert str(failure.value).startswith("epcsaft_equilibrium:phase_boundary_not_differentiable:")
    assert "parameter continuation: phase_disappeared" in str(failure.value)
    for theta, want in ((THETA_STAR, star), (THETA0, start)):
        for row in range(4):
            check_equilibrium_row(callback_row(text, [*TP0, *G0, *theta], row), want[row], (theta, row))



# M: the packet-3 MEA flash with the vapor support CO2, MEA and water; feed controls u = (CO2, MEA, water) mol.
# Reaction targets are affinities -R T ln K: K of R3, exp(-948.2312), underflows. U_STAR is CO2 x 1.05.
MEA_T, MEA_P, MEA_LN_K, C = 318.15, 5918.5286, (-605.348, -587.8, -948.2312, -25.1014, -298.6415), len(MEA)
U0 = (.25557798094241313 * 9.7292821, 9.7292821, 76.9751925)
U_STAR = (2.61091978889402, *U0[1:])


def mea_model() -> Mixture:
    return Mixture(Parameters.from_mapping(mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 3)), components=MEA))


def mea_problem(u: Any, vapor_support: Any = MEA[:3]) -> eq.Problem:
    reactions = [eq.Reaction(nu, affinity_j_per_mol=-GAS_CONSTANT_J_PER_MOL_K * MEA_T * a) for nu, a in zip(MEA_REACTIONS, MEA_LN_K, strict=True)]
    return dataclasses.replace(_mea_flash(MEA_P), phases=[eq.Phase("L", kind="liquid", support=MEA), eq.Phase("V", kind="vapor", support=vapor_support)],
                               reactions=reactions, feed=eq.Amounts(dict(zip(MEA[:3], u, strict=True))), row_tolerance=1e-12)


def mea_record(model: Mixture, vapor_support: Any = MEA[:3]) -> str:
    matrix = np.eye(C, 3).tolist()  # the 9 x 3 identity on CO2, MEA and water
    options = eq.Continuation(initial_step=0.25, minimum_step=0.01, max_steps=40, max_retries_per_step=2)
    return eq.asl_record(model, mea_problem(U0, vapor_support), options, [0.0] * C, matrix, list(U0), 1, 0.03)


def test_vapor_liquid_record_equals_direct_engine() -> None:
    """M1: at u0 and u* all 18 values equal amounts[p] x[p][c] of the direct solve to 1e-12 relative (the six vapor ions
    exactly 0), and each gradient and packed Hessian equals solved_state_actions on the same state to 1e-12 relative."""
    model = mea_model()
    text = mea_record(model)
    assert "6:liquid," in text and "5:vapor," in text
    for u in (U0, U_STAR):
        direct = eq.solve_equilibrium(model, mea_problem(u))
        assert direct.success and direct.phase_count == 2
        amounts = [direct.amounts[p] * direct.mole_fractions[p * C + c] for p in range(2) for c in range(C)]
        want = native(model, u, mea_problem(u))
        for row in range(2 * C):
            got = callback_row(text, [MEA_T, MEA_P, *u], row, C)
            assert got[0] == pytest.approx(amounts[row], rel=1e-12, abs=0.0), (u, row)
            assert got[1:] == pytest.approx(want[row][1:], rel=1e-12, abs=0.0), (u, row)
        assert [callback_row(text, [MEA_T, MEA_P, *u], C + c, C)[0] for c in range(3, C)] == [0.0] * 6


def test_vapor_liquid_columns_match_central_differences() -> None:
    """M2, verification only: each feed control at h = 1e-4 u0 x {1, 1/4, 1/16}; every gradient entry meets
    |D - A| <= 1e-6 |A| + 10 max(eps, row_tolerance) (|f+| + |f-|)/2h, since a re-solve reproduces amounts to its row tolerance."""
    text, noise, q = mea_record(mea_model()), 10 * max(float(np.finfo(float).eps), 1e-12), np.array([MEA_T, MEA_P, *U0])
    exact = [fgh(text, q, row, 1, C)[1] for row in range(2 * C)]
    for b in range(2, 5):
        for h in (1e-4 * U0[b - 2] * s for s in (1.0, 0.25, 0.0625)):
            plus, minus = ([fgh(text, q + s * h * np.eye(5)[b], row, 0, C)[0] for row in range(2 * C)] for s in (1, -1))
            for row, gradient in enumerate(exact):
                fp, fm = plus[row], minus[row]
                assert abs((fp - fm) / (2 * h) - gradient[b]) <= 1e-6 * abs(gradient[b]) + noise * (abs(fp) + abs(fm)) / (2 * h), (row, b, h)


def test_vapor_liquid_ipopt_round_trip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """M3: with u_MEA and u_water fixed, Ipopt frees u_CO2 in (2.3, 2.9) from u0 and recovers u*_CO2 to 1e-6 relative
    from the liquid MEAH+ amount at u*; the external AMPL Ipopt exits with code 0 and reports no callback failure."""
    from idaes.core.solvers import get_solver
    from epcsaft.idaes import asl_library, solve_with_diagnostics
    solver, executable = get_solver(), shutil.which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    if not solver.available(exception_flag=False) or not Path(executable).is_file():
        pytest.skip("Ipopt executable unavailable")
    library = str(asl_library())
    monkeypatch.setenv("AMPLFUNC", library)
    m = ConcreteModel()
    m.u = Var(initialize=U0[0], bounds=(2.3, 2.9))
    m.amount = ExternalFunction(library=library, function=FUNCTION)
    m.target = Constraint(expr=m.amount(MEA_T, MEA_P, m.u, *U0[1:], mea_record(mea_model()), "0", "3") == 6.302671442747203)
    m.write(str(tmp_path / "roundtrip.nl"), format="nl")
    (tmp_path / "ipopt.opt").write_text("linear_solver mumps\n")
    external = subprocess.run([executable, "roundtrip.nl", "-AMPL"], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert external.returncode == 0 and "epcsaft_equilibrium failure" not in external.stderr, external.stdout + external.stderr
    assert "Optimal Solution Found" in (tmp_path / "roundtrip.sol").read_text()
    log = tmp_path / "ipopt.log"
    assert check_optimal_termination(solve_with_diagnostics(solver, m, logfile=log))
    assert "epcsaft_equilibrium failure" not in log.read_text()
    assert abs(value(m.u) - U_STAR[0]) <= 1e-6 * U_STAR[0]


def test_vapor_support_refusals() -> None:
    """A vapor support with a charged component is refused when the record is built and when it is read; two vapors and
    the previous record version are refused."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    model, contract = mea_model(), "invalid ASL affine feed/phase contract"
    with pytest.raises(ParameterError, match=contract):
        mea_record(model, MEA[:4])
    text = mea_record(model)
    vapor = "1:V,5:vapor,1:3,1:0,1:1,1:2,"
    assert vapor in text
    callback = PropertyExternalFunction(library=str(asl_library()), function=FUNCTION)
    for edited, cause in ((text.replace(vapor, "1:V,5:vapor,1:4,1:0,1:1,1:2,1:3,"), contract),
                          (text.replace("1:L,6:liquid,", "1:L,5:vapor,"), contract),
                          (text.replace("equilibrium.v9", "equilibrium.v8"), "")):
        with pytest.raises(RuntimeError, match="epcsaft_equilibrium:.*" + cause):
            callback.evaluate([MEA_T, MEA_P, *U0, edited, "0", "3"])


# R: the reference MEA declaration (engine/data/reference/mea-nominally-unloaded, with its ideal calorics unless stated)
# with a declared liquid + vapor pair at 353.15 K and 45 kPa; q = (T, P, u_CO2, u_MEA, u_water), the loading of the
# Hilliard (2008) Cp row. Both phases guess the anchor's own solved compositions.
R_Q0 = (353.15, 45000.0, 0.358, 1.0, 7.929776437398854)
R_MEA_IDENTITY_GAP = 0.01


@functools.cache
def reference_mea(thermochemistry: bool = True) -> tuple[Mixture, Any]:
    """The model and target(q), the declared problem at q."""
    model, reactions, reference, guess, _ = nominally_unloaded_mea(thermochemistry)

    def target(q: Any, liquid: Any = guess, vapor: Any = (0.01, 0.002, 0.988)) -> eq.Problem:
        return eq.Problem(T=q[0], P=q[1], row_tolerance=1e-10, topology_declared=True, reactions=reactions, neutral_reference=reference,
                          feed=eq.Amounts(dict(zip(MEA, (*q[2:], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0), strict=True))),
                          phases=[eq.Phase("L", kind="liquid", support=MEA, amount=eq.Free(), composition_guess=list(liquid)),
                                  eq.Phase("V", kind="vapor", support=MEA[:3], amount=eq.Free(), composition_guess=list(vapor))])
    x = eq.solve_equilibrium(model, target(R_Q0)).mole_fractions
    return model, lambda q: target(q, x[:C], x[C:C + 3])


def reference_record(thermochemistry: bool = True) -> str:
    model, target = reference_mea(thermochemistry)
    options = eq.Continuation(initial_step=0.25, minimum_step=1e-3, max_steps=64, max_retries_per_step=8)
    return eq.asl_record(model, target(R_Q0), options, [0.0] * C, np.eye(C, 3).tolist(), list(R_Q0[2:]), 1, R_MEA_IDENTITY_GAP)


def test_reference_continuation_fallback() -> None:
    model, target = reference_mea()
    q = (353.15, 41000.0, *R_Q0[2:])
    cold = eq.solve_equilibrium(model, target(q))
    assert cold.success and cold.requested_tolerance_met, cold.message
    cold_gap = cold.mole_fractions[1] - cold.mole_fractions[C + 1]
    assert cold_gap <= R_MEA_IDENTITY_GAP, cold_gap
    options = eq.Continuation(initial_step=0.25, minimum_step=1e-3, max_steps=64, max_retries_per_step=8)
    path = eq.continue_equilibrium(model, target(R_Q0), target(q), options, eq.solve_equilibrium(model, target(R_Q0)))
    assert path.success, path.message
    x = path.states[-1].mole_fractions
    continued_gap = x[1] - x[C + 1]
    assert continued_gap > R_MEA_IDENTITY_GAP, continued_gap
    seeded = target(q)
    seeded.phases[0].composition_guess = list(x[:C])
    seeded.phases[1].composition_guess = list(x[C:C + 3])
    direct = eq.solve_equilibrium(model, seeded)
    assert direct.success, direct.message
    want = native(model, q[2:], seeded)
    text = reference_record()
    for row in range(2 * C):
        assert callback_row(text, q, row, C) == pytest.approx(want[row], rel=1e-8, abs=1e-10), row


def test_reference_record_equals_direct_engine() -> None:
    """R1: compare the values, gradients and packed Hessians to direct solves at the anchor and perturbed states."""
    model, target = reference_mea()
    text = reference_record()
    for q in (R_Q0, (353.65, 45500.0, *R_Q0[2:]), (353.65, 45500.0, 0.36, *R_Q0[3:])):
        want = native(model, q[2:], target(q))
        for row in range(2 * C):
            got = callback_row(text, q, row, C)
            check_equilibrium_row(got, want[row], (q, row))


def central_differences(rows: list[int | None], feed_step: float) -> None:
    """Verification only: T at {1e-3, 2.5e-4, 6.25e-5} K, P at {0.45, 0.1125, 0.028125} Pa and feed j at feed_step u_j
    x {1, 1/4, 1/16} mol. Each value difference meets |D - A| <= 1e-6 |A| + 10 eps (|f+| + |f-|)/2h against its gradient
    entry, and each first-action difference meets it with tau 1e-5 against its Hessian entry, so every second action,
    including T-T, T-P and P-P, is checked from both of its columns."""
    text, eps, q = reference_record(), float(np.finfo(float).eps), np.array(R_Q0)
    exact = [fgh(text, q, row, 2, C) for row in rows]
    for b, h0 in enumerate((1e-3, 0.45, *(feed_step * u for u in R_Q0[2:]))):
        for h in (h0, h0 / 4, h0 / 16):
            plus, minus = ([fgh(text, q + s * h * np.eye(5)[b], row, 1, C) for row in rows] for s in (1, -1))
            for k, (_, gradient, hessian) in enumerate(exact):
                pairs = [(gradient[b], plus[k][0], minus[k][0], 1e-6)]
                pairs += [(hessian[a, b], plus[k][1][a], minus[k][1][a], 1e-5) for a in range(5)]
                for exact_value, fp, fm, tau in pairs:
                    assert abs((fp - fm) / (2 * h) - exact_value) <= tau * abs(exact_value) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (rows[k], b, h)


def test_reference_columns_match_central_differences() -> None:
    """R2: every amount row with feed steps 1e-5 u_j x {16, 4, 1} mol; at 2.5e-6 u_water the re-solve noise in the P
    action (1e-13 relative) exceeds the 10 eps allowance on the small P-u_water entries."""
    central_differences(list(range(2 * C)), 1.6e-4)

@pytest.mark.application
def test_reference_temperature_pressure_ipopt_round_trip(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """R3: with u fixed at the anchor, Ipopt (tol 1e-10, "Optimal Solution Found" only) frees T in [353.15, 354.15] K and
    P in [44000, 46000] Pa from the anchor and recovers (353.65 K, 45500 Pa) from the vapor CO2 and liquid carbonate amounts
    there, each relative to its target, within |J*^-1| (tol + 1e-12) rounded up: 6e-9 K and 1.1e-5 Pa. The external AMPL
    Ipopt exits with code 0 and reports no callback failure."""
    from idaes.core.solvers import get_solver
    from epcsaft.idaes import asl_library, solve_with_diagnostics
    solver, executable = get_solver(), shutil.which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    if not solver.available(exception_flag=False) or not Path(executable).is_file():
        pytest.skip("Ipopt executable unavailable")
    library = str(asl_library())
    monkeypatch.setenv("AMPLFUNC", library)
    text = reference_record()
    m = ConcreteModel()
    m.T, m.P = Var(initialize=353.15, bounds=(353.15, 354.15)), Var(initialize=45000.0, bounds=(44000.0, 46000.0))
    m.amount = ExternalFunction(library=library, function=FUNCTION)
    m.co2 = Constraint(expr=m.amount(m.T, m.P, *R_Q0[2:], text, "1", "0") / 0.03306804468947244 == 1)
    m.carbonate = Constraint(expr=m.amount(m.T, m.P, *R_Q0[2:], text, "0", "6") / 0.0006570839846201848 == 1)
    m.write(str(tmp_path / "roundtrip.nl"), format="nl")
    (tmp_path / "ipopt.opt").write_text("linear_solver mumps\ntol 1e-10\nacceptable_iter 0\n")
    external = subprocess.run([executable, "roundtrip.nl", "-AMPL"], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert external.returncode == 0 and "epcsaft_equilibrium failure" not in external.stderr, external.stdout + external.stderr
    assert "Optimal Solution Found" in (tmp_path / "roundtrip.sol").read_text()
    solver.options["tol"] = 1e-10
    log = tmp_path / "ipopt.log"
    assert check_optimal_termination(solve_with_diagnostics(solver, m, logfile=log))
    assert "Optimal Solution Found" in log.read_text() and "epcsaft_equilibrium failure" not in log.read_text()  # not "Acceptable"
    assert abs(value(m.T) - 353.65) <= 6e-9 and abs(value(m.P) - 45500.0) <= 1.1e-5, (value(m.T), value(m.P))


H_ANCHOR = float.fromhex("-0x1.28afb4ecf2405p+21")  # -2430454.6156964325 J, the direct native SystemEnthalpy at R_Q0


def check_outlet(text: str, q: Any, function: str, index: int, expected: list[float]) -> None:
    name = "epcsaft_equilibrium_" + function
    args = [*q, text, str(index)]
    n = len(q)
    value, _, _ = raw(name + "_value", args, 0)
    first, gradient, unused = raw(name + "_first_order", args, 2)
    assert np.isnan(unused[:n * (n + 1) // 2]).all()
    exact, g, h = raw(name, args, 2)
    for actual, want in (([value], expected[:1]), ([first, *gradient[:n]], expected[:n + 1]),
                         ([exact, *g[:n], *h[:n * (n + 1) // 2]], expected)):
        for i, (a, b) in enumerate(zip(actual, want, strict=True)):
            # A present solid's SI is zero in decades along the saturated branch.
            scale = max(abs(a), abs(b), 1.0 if function == "solid_saturation_index" else 0.0)
            assert np.isfinite([a, b]).all() and abs(a - b) <= max(1e-12 * scale, 1e-10 * scale), (name, i, a, b)


def test_reactive_vl_outlets() -> None:
    model, target = reference_mea()
    text = reference_record()
    kind = eq.SolvedStateObservableKind
    reads = [eq.SolvedStateObservable(kind.PhaseEnthalpy, p) for p in range(2)]
    reads.append(eq.SolvedStateObservable(kind.SystemEnthalpy))
    liquid, vapor, system = native(model, R_Q0[2:], target(R_Q0), reads=reads)
    for i, row in enumerate((liquid, vapor)):
        check_outlet(text, R_Q0, "phase_enthalpy", i, row)
    for a, b, total in zip(liquid, vapor, system, strict=True):
        scale = max(abs(a), abs(b), abs(total))
        assert np.isfinite([a, b, total]).all() and abs(a+b-total) <= max(1e-12 * scale, 1e-10 * scale)
    for selector in ("-1", "0.0", "2"):
        with pytest.raises(RuntimeError, match="selector|dimension mismatch"):
            raw("epcsaft_equilibrium_phase_enthalpy_value", [*R_Q0, text, selector], 0)


def test_reference_enthalpy_equals_direct_engine() -> None:
    """E1: compare system enthalpy (J) and its actions to direct solves at the anchor and perturbed states.
    Each order returns the same stored value."""
    model, target = reference_mea()
    text = reference_record()
    for q in (R_Q0, (353.65, 45500.0, *R_Q0[2:]), (353.65, 45500.0, 0.36, *R_Q0[3:])):
        values = [fgh(text, q, None, order, C)[0] for order in (0, 1)]  # before any Hessian at q
        got, want = callback_row(text, q, None, C), native(model, q[2:], target(q), enthalpy=True)[0]
        assert values == [got[0]] * 2
        if q == R_Q0:
            assert got[0] == pytest.approx(H_ANCHOR, rel=1e-10, abs=0.0)
        check_equilibrium_row(got, want, q)


def test_reference_enthalpy_matches_central_differences() -> None:
    """E2: the system enthalpy with feed steps 1e-5 u_j x {4, 1, 0.25} mol."""
    central_differences([None], 4e-5)


def test_enthalpy_parameter_columns_match_central_differences() -> None:
    from epcsaft import IdealPolynomial
    from tests.native_inputs import record as thermal_record
    base = water_isobutanol()
    form = IdealPolynomial([30.0, 0.0], 300.0, 1000.0, 50.0)
    model = Mixture(base.parameters, thermochemistry=thermal_record(form, form),
                    active_parameters=[regression.active_parameter(base.parameters, "k_ij", ("isobutanol", "water")),
                                       regression.active_parameter(base.parameters, "dispersion_energy_over_k", "isobutanol")])
    text, q, eps = record(model), np.array([*TP0, *G0, *THETA0]), float(np.finfo(float).eps)
    _, gradient, hessian = fgh(text, q, None, 2)
    for b, h0 in ((4, 1e-5), (5, 1e-3)):
        for h in (4 * h0, h0, 0.25 * h0):
            plus, minus = (fgh(text, q + s * h * np.eye(6)[b], None, 1) for s in (1, -1))
            pairs = [(gradient[b], plus[0], minus[0], 1e-6)]
            pairs += [(hessian[a, b], plus[1][a], minus[1][a], 1e-5) for a in range(6)]
            for exact, fp, fm, tau in pairs:
                assert abs((fp - fm) / (2 * h) - exact) <= tau * abs(exact) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (b, h)


def test_reference_adiabatic_flash_ipopt(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """E3: at 45 kPa and the anchor feed, Ipopt (tol 1e-10, "Optimal Solution Found" only) frees T in [353.15, 354.15] K
    from 353.15 K with H/H* = 1, H* = -2399045.378695539 J the direct native enthalpy at 353.65 K, and y equal to the vapor
    CO2 amount, so both callbacks read one state per q. With dH/dT / H* = -0.0295 1/K both rows stay unscaled, and the
    bounds (tol + 1e-12)/|dg/dT| and |da/dT| dT + tol + 1e-12 a* round up to 3.5e-9 K and 1.9e-10 mol about
    (353.65 K, a* = 0.040325995174790685 mol). The external AMPL Ipopt exits with code 0 and reports no callback failure."""
    from idaes.core.solvers import get_solver
    from epcsaft.idaes import asl_library, solve_with_diagnostics
    solver, executable = get_solver(), shutil.which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    if not solver.available(exception_flag=False) or not Path(executable).is_file():
        pytest.skip("Ipopt executable unavailable")
    library = str(asl_library())
    monkeypatch.setenv("AMPLFUNC", library)
    text = reference_record()
    m = ConcreteModel()
    m.T, m.y = Var(initialize=353.15, bounds=(353.15, 354.15)), Var(initialize=0.0)
    m.enthalpy = ExternalFunction(library=library, function=ENTHALPY)
    m.amount = ExternalFunction(library=library, function=FUNCTION)
    m.energy = Constraint(expr=m.enthalpy(m.T, R_Q0[1], *R_Q0[2:], text) / float.fromhex("-0x1.24da2b079186ep+21") == 1)
    m.co2 = Constraint(expr=m.y == m.amount(m.T, R_Q0[1], *R_Q0[2:], text, "1", "0"))
    m.write(str(tmp_path / "adiabatic.nl"), format="nl")
    (tmp_path / "ipopt.opt").write_text("linear_solver mumps\ntol 1e-10\nacceptable_iter 0\n")
    external = subprocess.run([executable, "adiabatic.nl", "-AMPL"], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert external.returncode == 0 and "epcsaft_equilibrium failure" not in external.stderr, external.stdout + external.stderr
    assert "Optimal Solution Found" in (tmp_path / "adiabatic.sol").read_text()
    solver.options["tol"] = 1e-10
    log = tmp_path / "ipopt.log"
    assert check_optimal_termination(solve_with_diagnostics(solver, m, logfile=log))
    assert "Optimal Solution Found" in log.read_text() and "epcsaft_equilibrium failure" not in log.read_text()  # not "Acceptable"
    assert abs(value(m.T) - 353.65) <= 3.5e-9 and abs(value(m.y) - 0.040325995174790685) <= 1.9e-10, (value(m.T), value(m.y))


def test_record_without_thermochemistry_refuses_only_enthalpy() -> None:
    """E4: the record with its thermochemistry block replaced by the absent flag is the record of the model without
    thermochemistry. There the enthalpy callback names missing_thermochemistry at orders 0, 1 and 2, and after each refusal
    the amount rows at that order equal those of the record with thermochemistry bitwise."""
    with_block, without = reference_record(), reference_record(False)
    start, end = with_block.index("1:1,17:standard_pressure,"), with_block.index("20:continuation_options,")
    assert with_block[:start] + "1:0," + with_block[end:] == without
    for order in (0, 1, 2):
        with pytest.raises(RuntimeError) as failure:
            fgh(without, R_Q0, None, order, C)
        assert str(failure.value).startswith("epcsaft_equilibrium:missing_thermochemistry:system.enthalpy:"), str(failure.value)
        assert "reference calorics need record anchors" in str(failure.value)
        for row in range(2 * C):
            got, want = (np.concatenate([np.ravel(x) for x in fgh(t, R_Q0, row, order, C) if x is not None]) for t in (without, with_block))
            check_equilibrium_row(got.tolist(), want.tolist(), (order, row))


# H: Held 2014 strategy 2 water/Na+/Cl- beside declared-present halite (tests/equilibrium/test_pure_solid.py declarations)
# at 298.15 K and 101325 Pa with 1 kg of water and 10 mol NaCl; q = (T, P, u_water, u_NaCl, eps/k[Na+], sigma[Cl-],
# k_ij[Cl-, water]). Rows 0-2 are the liquid amounts, row 3 the halite amount in mol of NaCl.
H_Q0 = (298.15, 101325.0, 55.508435061791985, 10.0, *(v for _, _, v in HALITE_PARAMETERS))
H_MATRIX = [[1.0, 0.0], [0.0, 1.0], [0.0, 1.0]]


def halite_problem(q: Any, amount: Any = None) -> eq.Problem:
    target = halite_in_water(10.0, amount or eq.Free(), q[0], q[1])
    target.phases = [eq.Phase("L", kind="liquid", support=HALITE_SPECIES)]
    target.feed = eq.Amounts(dict(zip(HALITE_SPECIES, (q[2], q[3], q[3]), strict=True)))
    return target


def halite(shift: tuple[str, float] = ("", 0.0)) -> tuple[Mixture, str]:
    model = held(shift, tuple(item for _, item, _ in HALITE_PARAMETERS))
    return model, eq.asl_record(model, halite_problem(H_Q0), OPTIONS, [0.0] * 3, H_MATRIX, list(H_Q0[2:4]), 0, 0.0)


def test_halite_record_equals_direct_engine() -> None:
    """H1: close the salt balance with halite present and compare all callback rows to direct solves.
    Each order returns the same stored value."""
    model, text = halite()
    assert model.active_parameter_values == list(H_Q0[4:])
    sodium, solid = (fgh(text, H_Q0, row, 0, 3, 1)[0] for row in (1, 3))
    assert solid > 0.0 and abs(solid + sodium - H_Q0[3]) <= 1e-13
    star = (*H_Q0[:6], H_Q0[6] + 0.01)
    for q, mixture_at in ((H_Q0, model), (star, halite(("pair/chloride-anion/water/k_ij", 0.01))[0])):
        want = native(mixture_at, q[2:4], halite_problem(q), matrix=H_MATRIX)
        values = [[fgh(text, q, row, order, 3, 1)[0] for row in range(4)] for order in (0, 1)]
        got = [callback_row(text, q, row, 3, 1) for row in range(4)]
        assert values == [[r[0] for r in got]] * 2
        for row in range(4):
            check_equilibrium_row(got[row], want[row], (q, row))


def test_halite_saturation_condition() -> None:
    """H2: at the callback's liquid the property record's solid row closes sum nu (ln x + ln phi) = l_s to 1e-12."""
    from tests.eos.test_asl_property_record import halite as property_halite, property_fgh
    _, text = halite()
    _, row_text, _, _ = property_halite()
    amounts = np.array([fgh(text, H_Q0, row, 0, 3, 1)[0] for row in range(3)])
    q = [*H_Q0[:2], *(amounts / amounts.sum()), *H_Q0[4:]]
    ln_x = np.log(q[3]) + np.log(q[4])
    residual = ln_x + property_fgh(row_text, q, 3, 0)[0] + property_fgh(row_text, q, 4, 0)[0] - property_fgh(row_text, q, 5, 0)[0]
    assert abs(residual) <= 1e-12, residual


def test_halite_columns_match_central_differences() -> None:
    """H3, H4, verification only: T at {4, 1, 0.25} 1e-3 K, P at {4, 1, 0.25} 1e3 Pa, u at {4, 1, 0.25} 1e-5 mol and theta at
    {4, 1, 0.25} 1e-5 max(1, |theta|). The gradient (tau 1e-6) and Hessian (tau 1e-5) differences meet
    |D - A| <= tau |A| + 10 eps (|f+| + |f-|)/2h. The halite column is the design's native
    one; dn_s/du_w = -m_s M_w and dn_s/du_NaCl = 1 (the saturated liquid does not move with the feed), so the u_NaCl
    Hessian row is zero and the liquid sodium row is the negative of the halite row elsewhere. The liquid water row is u_w
    exactly: its columns close that balance to 1e-14 of the largest halite entry of the same order. The u_NaCl Hessian column
    is that analytic zero, so its differences carry only re-solve noise (25 ulp of the gradient): 1e-13 replaces 10 eps there.
    At fixed saturation the amounts are affine in u_water, so check the u_water diagonal against analytic zero.
    Differencing this constant gradient at the smallest water step amplified the difference between re-solves."""
    _, text = halite()
    eps, q = float(np.finfo(float).eps), np.array(H_Q0)
    exact = [fgh(text, q, row, 2, 3, 1) for row in range(4)]
    solid = exact[3][1]
    assert np.sign(solid).tolist() == [-1, -1, -1, 1, 1, 1, -1]
    assert abs(solid[2] + exact[1][0] / H_Q0[2]) <= 1e-15 and abs(solid[3] - 1.0) <= 1e-15
    # Compare the analytic zero at the derivative reference's working precision.
    zero = 1e-10 * np.abs(exact[3][2]).max()
    assert max(np.abs(exact[1][2][3]).max(), np.abs(exact[3][2][3]).max()) <= zero
    assert max(abs(row[2][2, 2]) for row in exact[1:]) <= zero
    floor = eps ** 2 * np.abs(exact[3][2]).max()  # the differences keep their own resolution; only the zero above is relaxed
    water = exact[0]
    # The two identities below hold exactly in the equations. The amount is the solved endpoint, which moves by ulps with
    # Ipopt's bounds and linear solver (MA57 one ulp, MUMPS two), so it meets the equilibrium-row criterion
    # EQUILIBRIUM_ROW_RESIDUAL = 1e-10 relative; the gradient row is exact to rounding.
    assert abs(water[0] - H_Q0[2]) <= 1e-10 * H_Q0[2] and np.abs(water[1] - np.eye(7)[2]).max() <= 1e-14 * np.abs(solid).max()
    assert np.abs(water[2]).max() <= 1e-14 * np.abs(exact[3][2]).max()
    assert np.delete(exact[1][1] + solid, 3) == pytest.approx(0.0, abs=1e-15)
    assert np.delete(exact[1][2] + exact[3][2], 3) == pytest.approx(0.0, abs=eps * np.abs(exact[3][2]).max())
    for b, h0 in enumerate((1e-3, 1e3, 1e-5, 1e-5, *(1e-5 * max(1.0, abs(t)) for t in H_Q0[4:]))):
        for h in (4 * h0, h0, 0.25 * h0):
            plus, minus = ([fgh(text, q + s * h * np.eye(7)[b], row, 1, 3, 1) for row in range(4)] for s in (1, -1))
            for row, (_, gradient, hessian) in enumerate(exact[1:], 1):
                pairs = [(gradient[b], plus[row][0], minus[row][0], 1e-6)]
                pairs += [(hessian[a, b], plus[row][1][a], minus[row][1][a], 1e-5)
                          for a in range(7) if (a, b) != (2, 2)]
                noise = 1e-13 if b == 3 else 10 * eps
                for exact_value, fp, fm, tau in pairs:
                    assert abs((fp - fm) / (2 * h) - exact_value) <= tau * abs(exact_value) + noise * (abs(fp) + abs(fm)) / (2 * h) + floor, (row, b, h)


def test_halite_onset_and_interval_name_the_cause_and_recover() -> None:
    """H5: below the solubility (6.0 mol NaCl) halite is absent, and above its law (308.16 K) the solve is refused; each
    names its cause, and the next call at q0 returns the q0 value bitwise. At 6.30 mol halite is present."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    _, text = halite()
    callback = PropertyExternalFunction(library=str(asl_library()), function=SOLID)
    start = callback.evaluate([*H_Q0, text, "0"])
    for q, cause in (((*H_Q0[:3], 6.0, *H_Q0[4:]), "phase_boundary_not_differentiable:solid[0].amount: solid halite is absent at the solved state"),
                     ((308.16, *H_Q0[1:]), "outside_interval:solid[0].amount: solid halite: temperature outside reaction correlation")):
        with pytest.raises(RuntimeError) as failure:
            callback.evaluate([*q, text, "0"])
        assert str(failure.value).startswith("epcsaft_equilibrium:" + cause), str(failure.value)
        assert callback.evaluate([*H_Q0, text, "0"]).hex() == start.hex()
    assert callback.evaluate([*H_Q0[:3], 6.30, *H_Q0[4:], text, "0"]) > 0.0  # tests/equilibrium/test_pure_solid.py owns the solubility


def test_halite_temperature_ipopt(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """H6: with u and theta fixed, Ipopt (exact Hessian, tol 1e-12, "Optimal Solution Found" only) frees T in [288.15,
    308.15] K from 298.15 K and recovers 303.15 K from the halite amount there, the native 3.633567004371989 mol: dn_s/dT =
    -0.0127 mol/K at 303.15 K, so 1e-8 K is 1.27e-10 mol and the unscaled amount residual must be at most 1e-11 mol. The
    external AMPL Ipopt returns the same temperature and reports no callback failure."""
    from idaes.core.solvers import get_solver
    from pyomo.opt import ReaderFactory  # type: ignore[import-untyped]
    from epcsaft.idaes import PropertyExternalFunction, asl_library, solve_with_diagnostics
    solver, executable = get_solver(), shutil.which("ipopt") or str(Path.home() / ".idaes/bin/ipopt")
    if not solver.available(exception_flag=False) or not Path(executable).is_file():
        pytest.skip("Ipopt executable unavailable")
    library, target = str(asl_library()), 3.633567004371989
    monkeypatch.setenv("AMPLFUNC", library)
    _, text = halite()
    m = ConcreteModel()
    m.T = Var(initialize=298.15, bounds=(288.15, 308.15))
    m.solid = ExternalFunction(library=library, function=SOLID)
    m.amount = Constraint(expr=m.solid(m.T, *H_Q0[1:], text, "0") == target)
    m.write(str(tmp_path / "halite.nl"), format="nl")
    (tmp_path / "ipopt.opt").write_text("linear_solver mumps\ntol 1e-12\nacceptable_iter 0\n")
    external = subprocess.run([executable, "halite.nl", "-AMPL"], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert external.returncode == 0 and "epcsaft_equilibrium failure" not in external.stderr, external.stdout + external.stderr
    sol = ReaderFactory("sol")(str(tmp_path / "halite.sol"))
    assert "Optimal Solution Found" in str(sol.solver.message)
    external_T = sol.solution(0).variable["v0"]["Value"]
    solver.options["tol"] = 1e-12
    log = tmp_path / "ipopt.log"
    result = solve_with_diagnostics(solver, m, logfile=log)
    assert check_optimal_termination(result) and result.solver.error_rc == 0
    assert "Optimal Solution Found" in log.read_text() and "epcsaft_equilibrium failure" not in log.read_text()
    residual = PropertyExternalFunction(library=library, function=SOLID).evaluate([value(m.T), *H_Q0[1:], text, "0"]) - target
    print(f"H6 T={value(m.T)!r} K dT={value(m.T) - 303.15:.3e} K residual={residual:.3e} mol external T={external_T!r} K")
    assert abs(value(m.T) - 303.15) <= 1e-8 and abs(residual) <= 1e-11 and abs(external_T - 303.15) <= 1e-8


def test_halite_record_refusals() -> None:
    """H7: a Pinned(0) and a scalar-K halite are refused when the record is built; with halite present the system enthalpy
    is refused at every order naming the solid, and in a native batch it loses its value and action while the amounts keep
    theirs."""
    model, text = halite()
    with pytest.raises(ParameterError, match="invalid ASL affine feed/phase contract"):
        eq.asl_record(model, halite_problem(H_Q0, eq.Pinned(0.0)), OPTIONS, [0.0] * 3, H_MATRIX, list(H_Q0[2:4]), 0, 0.0)
    scalar = halite_problem(H_Q0)
    scalar.solids = [dataclasses.replace(scalar.solids[0], correlation=None, equilibrium_constant=37.9)]
    with pytest.raises(ValueError, match=r"ASL solid rows require a ln K\(T\) law"):
        eq.asl_record(model, scalar, OPTIONS, [0.0] * 3, H_MATRIX, list(H_Q0[2:4]), 0, 0.0)
    for order in (0, 1, 2):
        with pytest.raises(RuntimeError) as failure:
            fgh(text, H_Q0, None, order, 3, 1)
        assert str(failure.value).startswith("epcsaft_equilibrium:missing_thermochemistry:system.enthalpy: solid halite has no enthalpy record")
    target = halite_problem(H_Q0)
    central = eq.solve_equilibrium(model, target)
    kinds = (eq.SolvedStateObservableKind.SystemEnthalpy, eq.SolvedStateObservableKind.SolidAmount)
    request = eq.SolvedStateActionRequest([eq.SolvedStateObservable(k) for k in kinds],
                                          [eq.SolvedStateActionDirection(0.0, 0.0, [1.0, 0.0, 0.0], [0.0] * 3)])
    enthalpy, solid = eq.solved_state_actions(eq.compile_problem(model, target), central, request).results
    assert (enthalpy.status, enthalpy.value, enthalpy.action) == (eq.SolvedStateActionStatus.MissingThermochemistry, None, None)
    assert solid.value == central.solid_amounts[0] and solid.action is not None and solid.action < 0.0


def test_conserved_ionic_trace_in_solid_liquid_equilibrium() -> None:
    """Add LiCl to a halite-saturated liquid with zero Li and a positive NaCl background."""
    lithium = "lithium-cation"
    species = (*HALITE_SPECIES, lithium)
    model = Mixture(Parameters.from_json(parameters_json("held-2014-strategy2", 1), components=species))
    q0 = [*H_Q0[:4], 0.0]
    matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0]]

    def problem(salt: float, support: tuple[str, ...] = species) -> eq.Problem:
        target = halite_problem(q0)
        target.phases = [eq.Phase("L", kind="liquid", support=support)]
        target.neutral_reference = eq.NeutralReference(solvent=species[0],
            solute_molality_ratios={species[1]: 1.0, species[2]: 2.0, lithium: 1.0}, standard_molality_mol_per_kg=1.0)
        w, nacl = q0[2:4]
        target.feed = eq.Amounts(dict(zip(species, (w, nacl, nacl + salt, salt), strict=True)))
        return target

    def make_record(anchor: float, support: tuple[str, ...] = species) -> str:
        return eq.asl_record(model, problem(anchor, support), OPTIONS, [0.0] * 4, matrix, [*q0[2:4], anchor], 0, 0.0)

    def rows(text: str) -> list[list[float]]:
        return [callback_row(text, q0, row, 4, 1) for row in (3, 4)]

    text = make_record(0.0)
    trace, solid = rows(text)
    assert trace == [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, *([0.0] * 15)]
    assert np.asarray(rows(make_record(0.1))).tobytes() == np.asarray([trace, solid]).tobytes()
    with pytest.raises(RuntimeError, match="epcsaft_equilibrium:ionic_insertion:"):
        rows(make_record(0.0, HALITE_SPECIES))
    with pytest.raises(RuntimeError, match="epcsaft_equilibrium:missing_thermochemistry:system.enthalpy:"):
        fgh(text, q0, None, 2, 4, 1)
    assert np.asarray(rows(text)).tobytes() == np.asarray([trace, solid]).tobytes()

    # The two second-order one-sided stencils use independently solved interior states.
    def differences(h: float) -> np.ndarray:
        values = [eq.solve_equilibrium(model, problem(i * h)) for i in range(4)]
        assert all(r.success and r.requested_tolerance_met for r in values)
        a, b, c, d = (r.solid_amounts[0] for r in values)
        return np.array([(-3 * a + 4 * b - c) / (2 * h), (2 * a - 5 * b + 4 * c - d) / h**2])

    exact = np.array([solid[5], solid[-1]])
    wide, narrow = differences(0.04), differences(0.02)
    np.testing.assert_allclose(narrow, exact, rtol=1e-4, atol=0.0)
    assert np.all(np.abs(wide - exact) > 3 * np.abs(narrow - exact))


def raw(function: str, arguments: list[Any], order: int) -> Any:
    """The wrapper's raw call with every argument variable and a buffer for each derivative order through `order`."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    return PropertyExternalFunction(library=str(asl_library()), function=function)._evaluate(arguments, [False] * len(arguments), order)


@pytest.mark.parametrize("function", [FUNCTION, ENTHALPY, SOLID])
def test_first_order_names_compute_no_hessian(function: str) -> None:
    """Q1: each `_first_order` name, at a state it enters first, agrees with the direct Engine's value and gradient and returns
    NaN in every Hessian entry; the exact amount name called next at that state returns the direct Engine's Hessian."""
    if function == FUNCTION:
        model = water_isobutanol()
        text, q, away, strings = record(model), [*TP0, *G0, *THETA0], [*TP0, *G1, *THETA0], ["0", "1"]
        want = native(model, G0)[1]
    elif function == ENTHALPY:
        model, target = reference_mea()
        text, q, away, strings = reference_record(), [*R_Q0], [353.65, 45500.0, *R_Q0[2:]], []
        want = native(model, R_Q0[2:], target(R_Q0), enthalpy=True)[0]
    else:
        model, text = halite()
        q, away, strings = [*H_Q0], [*H_Q0[:6], H_Q0[6] + 0.01], ["0"]
        want = native(model, H_Q0[2:4], halite_problem(H_Q0), matrix=H_MATRIX)[3]
    n = len(q)
    raw(function, [*away, text, *strings], 0)  # the record now holds another state
    value, _, _ = raw(function + "_value", [*q, text, *strings], 0)
    assert value == pytest.approx(want[0], rel=1e-10, abs=0.0)
    v, g, h = raw(function + "_first_order", [*q, text, *strings], 2)
    check_equilibrium_row([v, *g[:n]], want[:1 + n], function)
    assert np.isnan(h[:n * (n + 1) // 2]).all(), function
    if function == FUNCTION:
        v, g, h = raw(function, [*q, text, *strings], 2)
        check_equilibrium_row([v, *g[:n], *h[:n * (n + 1) // 2]], want, function)


def test_pynumero_equilibrium_derivative_orders() -> None:
    import pyomo.environ as pyo  # type: ignore[import-untyped]
    from pyomo.contrib.pynumero.asl import AmplInterface  # type: ignore[import-untyped]
    from pyomo.contrib.pynumero.interfaces.pyomo_nlp import PyomoNLP  # type: ignore[import-untyped]

    from epcsaft.idaes import asl_library
    from epcsaft.pynumero import EquilibriumPyomoNLP

    if not AmplInterface.available():
        pytest.skip("PyNumero ASL library unavailable; run `idaes get-extensions`")

    model = pyo.ConcreteModel()
    model.u = pyo.Var(initialize=0.0, bounds=(-1.0, 2.0))
    model.amount = pyo.ExternalFunction(library=str(asl_library()), function=FUNCTION)
    model.balance = pyo.Constraint(
        expr=model.amount(TP0[0] + model.u, TP0[1], *G0, *THETA0, record(water_isobutanol()), "0", "1") == 0.0
    )
    model.cost = pyo.Objective(expr=model.u**3)
    default = PyomoNLP(model)
    x1, x2 = np.array([0.0]), np.array([1.0])

    def equal(got: Any, want: Any) -> None:
        np.testing.assert_allclose(got, want, atol=1e-10 * np.max(np.abs(want)), rtol=0.0)

    expected = []
    for x in (x1, x2):
        default.set_primals(x)
        default.set_duals(np.array([2.0]))
        default.set_obj_factor(0.5)
        expected.append((default.evaluate_jacobian().data, default.evaluate_hessian_lag().data))
    assert abs(expected[0][0][0] - expected[1][0][0]) > 1e-10 * abs(expected[1][0][0])
    assert abs(expected[0][1][0] - expected[1][1][0]) > 1e-10 * abs(expected[1][1][0])

    for i in (0, 1):
        deferred = EquilibriumPyomoNLP(model)
        deferred.set_duals(np.array([2.0]))
        deferred.set_obj_factor(0.5)
        deferred.set_primals(x1)
        deferred.evaluate_constraints()
        x = (x1, x2)[i]
        if i == 1:
            deferred.set_primals(x)
        equal(deferred.evaluate_jacobian().data, expected[i][0])
        equal(deferred.evaluate_hessian_lag().data, expected[i][1])

    deferred.set_primals(x1)
    deferred.evaluate_constraints()
    equal(deferred.evaluate_jacobian().data, expected[0][0])
    equal(deferred.evaluate_hessian_lag().data, expected[0][1])
    deferred.set_duals(np.array([1.0]))
    default.set_primals(x1)
    default.set_duals(np.array([1.0]))
    equal(deferred.evaluate_hessian_lag().data, default.evaluate_hessian_lag().data)


def test_candidate_record_grammar_and_inactive_anchor() -> None:
    model, legacy = halite()

    def emit(target: eq.Problem, *, warm: bool = False) -> str:
        return eq.asl_record(model, target, OPTIONS, [0.] * 3, H_MATRIX, list(H_Q0[2:4]), 0, 0.,
                             candidate_solids=True, warm_start=warm)

    text = emit(halite_problem(H_Q0))
    assert text.startswith("27:epcsaft.asl.equilibrium.v10,")
    assert text == legacy.replace("26:epcsaft.asl.equilibrium.v9,", "27:epcsaft.asl.equilibrium.v10,", 1)
    with pytest.raises(ValueError, match="candidate solids"):
        emit(halite_problem(H_Q0), warm=True)
    with pytest.raises(ValueError, match="solid amount free"):
        emit(halite_problem(H_Q0, eq.Pinned(0.)))
    p = halite_problem(H_Q0)
    with pytest.raises(ValueError, match="distinct nonempty"):
        emit(dataclasses.replace(p, solids=[p.solids[0]] * 2))
    with pytest.raises(ValueError, match="candidate solids"):
        record(water_isobutanol(), candidate_solids=True)
    empty = record(water_isobutanol()).replace("26:epcsaft.asl.equilibrium.v9,", "27:epcsaft.asl.equilibrium.v10,", 1)
    with pytest.raises(RuntimeError, match="candidate solids"):
        fgh(empty, [*TP0, *G0, *THETA0], 0, 0)
    with pytest.raises(ValueError, match="1 to 64"):
        emit(dataclasses.replace(p, solids=[dataclasses.replace(p.solids[0], name=f"s{i}") for i in range(65)]))
    low = (*H_Q0[:3], 6., *H_Q0[4:])
    inactive = eq.asl_record(model, halite_problem(low), OPTIONS, [0.] * 3, H_MATRIX, list(low[2:4]), 0, 0.,
                             candidate_solids=True)
    assert all(x == 0. for x in callback_row(inactive, low, 3, 3, 1))
    assert fgh(inactive, H_Q0, 3, 1, 3, 1)[0] > 0.
    with pytest.raises(RuntimeError, match="outside_interval"):
        fgh(inactive, (308.16, *low[1:]), 3, 0, 3, 1)
    assert fgh(inactive, low, 3, 0, 3, 1)[0] == 0.


def test_candidate_vapor_liquid() -> None:
    # A manufactured highly soluble salt leaves the reference VL split intact.
    model, target = reference_mea()
    p = target(R_Q0)
    salt = eq.Solid("test-salt", formula={MEA[3]: 1., MEA[5]: 1.}, molar_volume_m3_per_mol=3e-5,
                    reference=eq.ReactionReference(eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution, 101325.),
                    correlation=eq.ReactionLogPolynomial(30., 0., 0., 0., 353.15, 340., 360., "molality-infinite-dilution"))
    p.solids = [salt]
    text = eq.asl_record(model, p, OPTIONS, [0.] * C, np.eye(C, 3).tolist(), list(R_Q0[2:]), 1,
                         R_MEA_IDENTITY_GAP, candidate_solids=True)
    assert all(x == 0. for x in callback_row(text, R_Q0, 2*C, C, 2))
    expected = eq.solve_equilibrium(model, target(R_Q0))
    assert expected.success
    for phase in range(2):
        actual = fgh(text, R_Q0, phase*C + 1, 0, C, 2)[0]
        assert abs(actual - expected.amounts[phase]*expected.mole_fractions[phase*C + 1]) <= 1e-10


def test_candidate_salt_traversal() -> None:
    from tests.equilibrium.test_halite_sylvite import (
        INVARIANT_FEED, TERNARY, liquid_molalities, mixture, problem,
    )
    from tests.native_inputs import HALITE_P, HALITE_T, WATER_MOLAR_MASS

    model = mixture(TERNARY)
    water = 1./WATER_MOLAR_MASS
    matrix = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 1., 1.]]

    def target(a: float, b: float) -> eq.Problem:
        p = problem(HALITE_T, a, b)
        p.phases = [eq.Phase("L", kind="liquid", support=TERNARY)]
        p.feed = eq.Amounts(dict(zip(TERNARY, (water, a, b, a+b), strict=True)))
        return p

    reference = eq.solve_equilibrium(model, target(*INVARIANT_FEED))
    assert reference.success, reference.message
    _, na, k, _ = liquid_molalities(reference)
    text = eq.asl_record(model, target(*INVARIANT_FEED), OPTIONS, [0.] * 4, matrix, [water, *INVARIANT_FEED], 0, 0.,
                         candidate_solids=True)
    regular = [(na+x, k+y) for x, y in ((-.5, -.5), (-.2, -.2), (-.2, 1.), (-.1, 1.), (.1, 1.), (.2, 1.),
                                         (1., .2), (1., .1), (1., -.1), (1., -.2), (.5, .5), (1., 1.))]
    expected = [native(model, [water, a, b], target(a, b), matrix=matrix) for a, b in regular]
    for order in (range(12), reversed(range(12)), (1, 9, 3, 8, 7, 4, 6, 11, 0, 10, 5, 2)):
        for index in order:
            q = (HALITE_T, HALITE_P, water, *regular[index])
            for row in (1, 2, 4, 5):
                got = callback_row(text, q, row, 4, 1)
                want = expected[index][row]
                if row >= 4 and want[0] == 0:
                    assert all(x == 0. for x in got)
                # One mol and one unit of each caller coordinate set the absolute scales.
                for x, y in zip(got, want, strict=True):
                    scale = max(1., abs(y))
                    assert np.isfinite(x) and np.isfinite(y) and abs(x-y) <= max(1e-12*scale, 1e-10*scale)
            if index == 6:
                with pytest.raises(RuntimeError, match="outside_interval"):
                    fgh(text, (308.16, *q[1:]), 4, 0, 4, 1)
    for a, b, missing in ((na, k+1., 0), (na+1., k, 1), (na, k, 0)):
        args = [HALITE_T, HALITE_P, water, a, b, text, str(missing)]
        assert raw(SOLID + "_value", args, 0)[0] == 0.
        for suffix, degree in (("", 0), ("_first_order", 0), ("_first_order", 1), ("", 2)):
            with pytest.raises(RuntimeError, match="phase_boundary_not_differentiable"):
                raw(SOLID + suffix, args, degree)


def v11_outlets(m: Mixture, p: eq.Problem, text: str, q: list[float],
                directions: list[eq.SolvedStateActionDirection], reads: dict[str, eq.SolvedStateObservable]) -> None:
    """Each live callback must preserve every packed cross term in control order."""
    c, r = eq.compile_problem(m, p), eq.solve_equilibrium(m, p)
    assert r.success and text.startswith("27:epcsaft.asl.equilibrium.v11,")
    assert len(directions) == len(q)

    def batch(*ds: eq.SolvedStateActionDirection) -> Any:
        return eq.solved_state_actions(c, r, eq.SolvedStateActionRequest(list(reads.values()), list(ds))).results

    first = [batch(d) for d in directions]
    second = [batch(i, j) for k, j in enumerate(directions) for i in directions[:k+1]]
    for k, (name, observable) in enumerate(reads.items()):
        row = [first[0][k].value, *(b[k].action for b in first), *(b[k].action for b in second)]
        assert np.isfinite(row).all() and observable.phase is not None
        check_outlet(text, q, name, observable.phase, row)
        with pytest.raises(RuntimeError, match="selector|dimension mismatch"):
            raw("epcsaft_equilibrium_" + name, [*q, text, "63"], 2)


@pytest.mark.parametrize("unit", ["ph", "pe", "eh_v"])
def test_v11_open_actions(unit: str) -> None:
    from tests.equilibrium.test_open_specs import A, B, D, H, K, Observable, W, close, electrolyte, half, open_case

    # Shorter synthetic solvent molar mass makes the molal pH target negative.
    m = electrolyte(mass=9.)
    desc: eq.OpenCondition = eq.PH("L", H, W, 0.) if unit == "ph" else eq.Redox("L", half(.01), **{unit: 0.})
    p, closed = open_case(m, desc)
    target = eq.condition(m, closed, desc).actual
    assert target < 0.
    matrix = [[1., 0.], [0., 1.], [0., 1.], [0., 0.]]
    text = eq.asl_record(m, p, OPTIONS, [0., 0., 0., .1], matrix, [1., .02], 0, 0.)
    q = [280., 5e6, 1., .02, .03, target]
    directions = [D(1., 0., [], []), D(0., 1., [], []), D(0., 0., [1., 0., 0., 0.], []),
                  D(0., 0., [0., 1., 1., 0.], []), D(0., 0., [], [1.]), D(0., 0., [], [], condition_targets=[1.])]
    v11_outlets(m, p, text, q, directions, {"titrant_amount": Observable(K.TitrantAmount, 0),
                                           "condition_value": Observable(K.ConditionValue, 0)})
    name = "epcsaft_equilibrium_titrant_amount_value"
    moved = [*q[:-1], target+1e-5]
    close(raw("epcsaft_equilibrium_condition_value_value", [*moved, text, "0"], 0)[0], moved[-1])
    assert abs(raw(name, [*moved, text, "0"], 0)[0] - .04) > 1e-8
    close(raw(name, [*q[:3], .021, *q[4:], text, "0"], 0)[0], .039)
    with pytest.raises(RuntimeError, match="outside_interval"):
        raw(name, [*q[:3], -.01, *q[4:], text, "0"], 0)
    close(raw(name, [*q, text, "0"], 0)[0], .04)
    if unit == "ph":
        # A structurally invalid anchor selects an anion as hydrogen.
        malformed = text.replace("2:pH,1:0,1:1,", "2:pH,1:0,1:2,")
        with pytest.raises(RuntimeError, match="untyped:.*invalid anchor declaration"):
            raw(name, [*q, malformed, "0"], 0)
        bounded = dataclasses.replace(p, feed=eq.Amounts({W: 1., B: .1}), titrants=[
            eq.Titrant("dose", {H: 1., A: 1.}, 0., .2, 0., eq.LoadingRatio("L", {H: 1.}, {W: 1.}, .2))])
        text = eq.asl_record(m, bounded, OPTIONS, [0., 0., 0., .1], matrix, [1., 0.], 0, 0.)
        args = [280., 5e6, 1., 0., .03, .2, text, "0"]
        with pytest.raises(RuntimeError, match="phase_boundary_not_differentiable"):
            raw("epcsaft_equilibrium_titrant_amount", args, 2)
        close(raw(name, args, 0)[0], .2)


@pytest.mark.parametrize("rigid", [False, True])
def test_v11_compartment_actions(rigid: bool) -> None:
    from tests.equilibrium.test_donnan import P, T, confined
    from tests.equilibrium.test_open_specs import D, K, Observable, close, electrolyte

    m = electrolyte((0, 1, -1, -1, 0))
    p = confined(m, rigid)
    matrix = [[0., 0.], [1., 1.], [1., 0.], [0., 1.], [0., 0.]]
    text = eq.asl_record(m, p, OPTIONS, [1., 0., 0., 0., .8], matrix, [.03, .06], 0, .1)
    assert not isinstance(p.phases, eq.Discover)
    control = p.phases[1].volume_m3 if rigid else -1e5
    assert control is not None
    q = [T, P, .03, .06, .03, 2e5, control]
    directions = [D(1., 0., [], []), D(0., 1., [], []), D(0., 0., [0., 1., 1., 0., 0.], []),
                  D(0., 0., [0., 1., 0., 1., 0.], []), D(0., 0., [], [1.]),
                  D(0., 0., [], [], pressure_offsets_pa=[1.] if rigid else [1., 0.]),
                  D(0., 0., [], [], phase_volumes_m3=[1.]) if rigid else D(0., 0., [], [], pressure_offsets_pa=[0., 1.])]
    v11_outlets(m, p, text, q, directions, {"potential_difference": Observable(K.PotentialDifference, 1, 0),
                                           "phase_volume": Observable(K.PhaseVolume, 1),
                                           "phase_pressure": Observable(K.PhasePressure, 1),
                                           "confined_charge": Observable(K.ConfinedCharge, 1)})
    name = "epcsaft_equilibrium_phase_pressure_value"
    if not rigid:
        close(raw(name, [*q[:-1], -2e5, text, "1"], 0)[0], P-2e5)
        close(raw(name, [*q, text, "1"], 0)[0], P-1e5)


def test_v11_withheld_voltage() -> None:
    from tests.equilibrium.test_donnan import P, T, osmotic
    from tests.equilibrium.test_open_specs import electrolyte

    m = electrolyte(kij=0.)
    p = osmotic(m)
    assert not isinstance(p.phases, eq.Discover)
    text = eq.asl_record(m, p, OPTIONS, [2., 0., 0., 0.], [[0.], [1.], [1.], [0.]], [.002], 0, 1e-8)
    args = [T, P, .002, 0., 0., p.phases[1].volume_m3, text, "1"]
    with pytest.raises(RuntimeError, match="central_property_unavailable"):
        raw("epcsaft_equilibrium_potential_difference", args, 2)
    assert raw("epcsaft_equilibrium_phase_pressure_value", args, 0)[0] > P
