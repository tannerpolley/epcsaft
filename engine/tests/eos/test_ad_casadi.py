"""CasADi must use the same vapor state and exact derivatives as the Engine."""

import gc
import sys
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, PressureActionDirection, PropertyObservable as O, ad
from epcsaft.ad.casadi import callback
from tests.native_inputs import same
from tests.packets import parameters_json


@pytest.fixture
def binary() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))


def test_optional_import(binary: Mixture, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "casadi", None)
    mapping = ad.pressure(binary, 300, 1e5, x=(0.3, 0.7), phase="vapor", observables=())
    with pytest.raises(ImportError, match=r"epcsaft\[casadi\]"):
        callback(mapping)


def test_symbolic_gradient_after_collection(binary: Mixture, evidence: Any) -> None:
    ca = pytest.importorskip("casadi")
    obs = (O.ResidualEnthalpy, O.ResidualEntropy)
    mapping = ad.pressure(binary, 300, 1e5, x=(0.3, 0.7), phase="vapor", observables=obs)
    props = callback(mapping)
    assert isinstance(props, ca.Callback)
    assert props.sparsity_in(0) == ca.Sparsity.dense(3, 1)
    assert props.sparsity_out(0) == ca.Sparsity.dense(2, 1)
    q = ca.MX.sym("q", 3)
    y = props(q)
    gibbs = y[0] - q[0] * y[1]
    evaluate = ca.Function("evaluate", [q], [y, ca.gradient(gibbs, q)])
    gc.collect()

    # Move off the chart center so neither the value nor its derivative can be cached there.
    T, P, x = 295.0, 1.2e5, (0.4, 0.6)
    values, gradient = evaluate([T, P, x[0]])
    state = binary.state(T, P=P, x=x, phase="vapor")
    same(evidence, "h_res", float(values[0]), state.residual_enthalpy, rtol=1e-10)
    same(evidence, "s_res", float(values[1]), state.residual_entropy, rtol=1e-10)
    directions = ((1, 0, (0, 0)), (0, 1, (0, 0)), (0, 0, (1, -1)))
    for i, (dt, dp, dx) in enumerate(directions):
        direct = binary.pressure_actions(T, P, phase="vapor", x=x, observables=obs,
                                         directions=[PressureActionDirection(dt, dp, dx)])
        dh, ds = (row.action for row in direct.results)
        assert dh is not None and ds is not None
        same(evidence, f"dg_res/{mapping.inputs[i].name}", float(gradient[i]),
             dh - T * ds - dt * state.residual_entropy, rtol=1e-10, atol=0)

    with pytest.raises(RuntimeError, match="branch changed"):
        evaluate([180, 3e6, 0.3])
    with pytest.raises(RuntimeError, match="Derivatives cannot be calculated"):
        ca.hessian(gibbs, q)


def test_refused_jacobian_preserves_native_cause() -> None:
    ca = pytest.importorskip("casadi")
    salt = Mixture(Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 3),
        components=("water", "lithium-cation", "chloride-anion"),
    ))
    mapping = ad.pressure(salt, 298.15, 1e5, phase="liquid", x=(1, 0, 0),
                          observables=(O.ResidualEnthalpy, O.LogFugacityCoefficient))
    props = callback(mapping)
    q = ca.MX.sym("q", 3)
    jac = ca.Function("salt_jacobian", [q], [ca.jacobian(props(q), q)])
    assert tuple(props(mapping.point).nonzeros()) == mapping.value(mapping.point)
    with pytest.raises(RuntimeError, match="IonicInsertion"):
        jac(mapping.point)


def test_constrained_pressure_and_target_sensitivity(binary: Mixture, evidence: Any) -> None:
    ca = pytest.importorskip("casadi")
    T, P, x = 300.0, 1e5, (0.3, 0.7)
    target = binary.state(T, P=P, phase="vapor", x=x).molar_density
    density = callback(ad.pressure(binary, T, P, phase="vapor", x=x, observables=()))
    u = ca.MX.sym("scaled_pressure")
    ratio = density(ca.vertcat(T, P * u, x[0])) / target
    solve = ca.nlpsol("solve", "ipopt", {"x": u, "f": u, "g": ratio}, {
        "ipopt.hessian_approximation": "limited-memory", "ipopt.tol": 1e-10,
        "ipopt.print_level": 0, "print_time": False,
    })
    result = solve(x0=1.2, lbg=1, ubg=1)
    assert solve.stats()["success"]
    same(evidence, "pressure_Pa", P * float(result["x"]), P, rtol=1e-10)
    same(evidence, "target_density", target * float(result["g"]), target, rtol=1e-10)
    # For min u subject to rho(P*u)/target = b, du*/db = -lambda at b = 1.
    sensitivity = -float(result["lam_g"]) * P / target
    direct = binary.pressure_actions(T, P, phase="vapor", x=x, observables=(),
                                     directions=[PressureActionDirection(0, 1, (0, 0))])
    same(evidence, "dP_drho", sensitivity, 1 / direct.density_action[0], rtol=1e-10)
