"""Stationary trial margins on the raw ASL pressure chart (#726)."""
from functools import cache
from itertools import combinations_with_replacement
import math
from typing import Any

import numpy as np
import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R
from epcsaft import Mixture, Parameters, _core, equilibrium as eq
from epcsaft.eos import phase_margin_asl_record, property_asl_record
from epcsaft.idaes import PropertyExternalFunction, asl_library
from tests.eos.test_asl_property_record import BRINE, methane_ethane, property_fgh, slice8_stencils
from tests.eos.test_neutral_properties import neutral_model
from tests.equilibrium.test_neutral_coexistence import CROSS, cross_model, package_rows, stability
from tests.equilibrium.test_neutral_phase_boundaries import bubble
from tests.native_inputs import held, same
from tests.packets import PACKETS, parameters_json


@cache
def callback(first: bool) -> PropertyExternalFunction:
    return PropertyExternalFunction(library=str(asl_library()),
                                    function="epcsaft_phase_margin" + ("_first_order" if first else ""))


def read(text: str, q: Any, row: int = 0, order: int = 0, *, first: bool = False) -> tuple[float, Any, Any]:
    v, g, h = callback(first).evaluate_fgh([*q, text, str(row)], fgh=order)
    n = len(q)
    hessian = np.array([[h[min(i, j) + max(i, j) * (max(i, j) + 1) // 2]
                         for j in range(n)] for i in range(n)]) if order == 2 else None
    return float(v), np.array(g[:n]) if order else None, hessian


def test_flash_and_dew(evidence: Any) -> None:
    model = methane_ethane()
    problem = eq.Problem(T=150., P=1e5, row_tolerance=1e-12,
                         phases=[eq.Phase("L", kind="liquid", composition_guess=(.1, .9)),
                                 eq.Phase("V", kind="vapor", composition_guess=(.95, .05))],
                         feed=eq.Amounts({"methane": .5, "ethane": .5}))
    result = eq.solve_equilibrium(model, problem)
    assert result.success, result.message
    x, y = (result.phase_mole_fractions(i) for i in range(2))
    theta = model.active_parameter_values
    text = phase_margin_asl_record(model, parent="liquid", trial=_core.PhaseKind.Vapor,
                                   composition={"ethane": .1, "methane": .9})
    tau, *w = [read(text, [150., 1e5, *x, *theta], i)[0] for i in range(3)]
    dew = phase_margin_asl_record(model, parent="vapor", trial="liquid", composition=x)
    low, high = [read(dew, [150., p, *y, *theta])[0] for p in (99000., 101000.)]
    evidence.observe("phase-margin/flash-dew", x=x, y=y, tau=tau, w=w, dew=[low, high])
    assert abs(tau) <= 1e-10  # EQUILIBRIUM_ROW_RESIDUAL
    np.testing.assert_allclose(w, y, rtol=1e-10, atol=1e-12)
    assert low > 0 > high


def test_bubble_pressure_derivative_and_stability_wiring(evidence: Any) -> None:
    model = neutral_model("CO2_N2")
    x = (.95, .05)
    result = eq.solve_equilibrium(model, bubble(model, 240., x, 5.15e6))
    assert result.success and result.pressure is not None, result.message
    p = result.pressure
    text = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition=(.4, .6))
    q = [240., p, *x]
    tau, g, _ = read(text, q, order=1)
    w = [read(text, q, i)[0] for i in (1, 2)]
    liquid = model.state(240., P=p, x=x, phase="liquid", derived_properties=True)
    vapor = model.state(240., P=p, x=w, phase="vapor", derived_properties=True)
    assert liquid.partial_molar_volume and vapor.partial_molar_volume
    expected = w @ (np.array(vapor.partial_molar_volume) - np.array(liquid.partial_molar_volume)) / (R * 240.)
    evidence.observe("phase-margin/bubble", pressure=p, tau=tau, w=w, dtau_dp=g[1], volume_identity=expected)
    assert abs(tau) <= 1e-10
    same(evidence, "phase-margin/P-dtau-dP", p*g[1], p*expected, atol=1e-12, rtol=1e-10)
    for factor in (.99, 1.01):
        value = read(text, [240., p*factor, *x])[0]
        assert value * (factor - 1) > 0
        # Same Engine, shared tangent-plane solver. This comparison checks wiring only.
        report = stability(model, 240., p*factor, x)
        # The near-pure CO2 seed returns to the parent and has zero gap on both sides.
        vapor_trial, = [t for t in report.trials if t.phase.kind == _core.PhaseKind.Vapor and t.seed == "ideal-gas"]
        same(evidence, f"phase-margin/bubble-wiring/{factor}", value, vapor_trial.quantities["tpd_over_rt"],
             atol=1e-12, rtol=1e-10)
        np.testing.assert_allclose([read(text, [240., p*factor, *x], i)[0] for i in (1, 2)],
                                   vapor_trial.composition, atol=1e-12, rtol=1e-10)


def test_water_pentanol_tie_line(evidence: Any) -> None:
    rows = package_rows(CROSS / "results", "retained-coexistence")
    lean, rich = (float(next(row["value"] for row in rows
                             if row["id"] == "C4-298.15" and row["package"] == "FeOs"
                             and row["phase"] == phase and row["quantity"] == "x" and row["component"] == "0"))
                  for phase in ("water-poor", "water-rich"))
    text = phase_margin_asl_record(cross_model("C4"), parent="liquid", trial="liquid", composition=(rich, 1-rich))
    outside, inside = [read(text, [298.15, 101300., x, 1-x])[0] for x in (lean-.001, lean+.001)]
    evidence.observe("phase-margin/LLE", tie_line=[lean, rich], outside=outside, inside=inside)
    assert outside > 0 > inside


def test_held_water_only_vapor(evidence: Any) -> None:
    model = held()
    x = (.96, .02, .02)
    result = eq.solve_equilibrium(model, bubble(model, 298.15, x, 3000.))
    assert result.success and result.pressure is not None, result.message
    text = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition={"water": 1.})
    prop = property_asl_record(model)
    for factor in (.99, 1.01):
        p = factor * result.pressure
        q = [298.15, p, *x]
        tau = read(text, q)[0]
        v = property_fgh(prop, [298.15, p, 1., 0., 0.], 2, 0, "vapor")[0]
        liquid = property_fgh(prop, q, 2, 0)[0]
        same(evidence, f"phase-margin/Held/{factor}", tau, v - math.log(x[0]) - liquid, atol=1e-12, rtol=0.)
        assert tau * (factor - 1) > 0
        assert read(text, q, 1)[0] == 1.


def test_two_neutrals_over_brine(evidence: Any) -> None:
    model = Mixture(Parameters.from_json(parameters_json("figiel-2025-reference-electrolytes", 4),
                                          components=(*BRINE, "ethanol")))
    text = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition=(.5, 0., 0., .5))
    q = np.array([298.15, 5000., .69, .02, .02, .27])
    z = np.array([0., 0., 0., 1., -1., 0.])
    rows = [read(text, q, i, 2) for i in (0, 1, 4)]
    tau, water, ethanol = (r[0] for r in rows)
    evidence.observe("phase-margin/two-neutrals", tau=tau, w=[water, ethanol], gz=[g @ z for _, g, _ in rows])
    assert water > 0 and ethanol > 0 and abs(water + ethanol - 1.) <= 1e-12
    # A neutral salt perturbation tests the projected curvature independently
    # of charge orthogonality, which a zero ion response would also satisfy.
    @cache
    def sample(at: tuple[float, ...]) -> np.ndarray:
        return np.array([[read(text, at, i)[0] for i in (0, 1, 4)], [1e-12]*3])

    salt = np.array([0., 0., 0., .002, .002, 0.])
    for index, (_, g, h) in enumerate(rows):
        checks = slice8_stencils(sample, q, {"salt": salt}, index, evidence, f"margin-brine-{index}",
                                 [("salt",), ("salt", "salt")])
        for exact, (_, ladder, allowance) in zip((g @ salt, salt @ h @ salt), checks, strict=True):
            assert abs(exact - ladder[-1, 0]) <= allowance
        assert abs(g @ z) <= 1e-10 * (abs(g) @ abs(z))
        assert np.all(abs(h @ z) <= 1e-10 * (abs(h) @ abs(z)))
    # Both neutral species must see the same gap on this restricted vapor support.
    prop = property_asl_record(model)
    for i, wi in [(0, water), (3, ethanol)]:
        v = property_fgh(prop, [*q[:2], water, 0., 0., ethanol], 2+i, 0, "vapor")[0]
        liquid = property_fgh(prop, q, 2+i, 0)[0]
        same(evidence, f"phase-margin/two-neutrals/{i}", tau, math.log(wi/q[i+2]) + v-liquid, atol=1e-10, rtol=0.)


def test_raw_weight_actions(evidence: Any) -> None:
    model = methane_ethane()
    text = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition=(.8, .2))
    q = np.array([200., 1e6, .4, 1.6, *model.active_parameter_values])
    axes = dict(zip(("T", "P", "methane", "ethane", "kij", "epsilon"),
                    np.diag([2., 2e4, .025, .04, .005, 2.]), strict=True))
    patterns = [*((a,) for a in axes), *combinations_with_replacement(axes, 2)]

    @cache
    def sample(at: tuple[float, ...]) -> np.ndarray:
        # Propagate the #726 dimensionless operand floor through the slice-8 stencil.
        return np.array([[read(text, at, i)[0] for i in range(3)], [1e-12]*3])

    scale = np.array([1., 1., 7., 7., 1., 1.])
    gradients = []
    for i, name in enumerate(("tau", "methane", "ethane")):
        before = read(text, q, i, 2, first=True)
        v, g, h = read(text, q, i, 2)
        for vf, gf, hf in (before, read(text, q, i, 2, first=True)):
            assert vf == v and np.isnan(hf).all()
            np.testing.assert_array_equal(gf, g)
        vs, gs, hs = read(text, q*scale, i, 2)
        np.testing.assert_allclose(vs, v, rtol=0., atol=1e-12)
        np.testing.assert_allclose(gs*scale, g, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(hs*np.outer(scale, scale), h, rtol=1e-12, atol=1e-12)
        dot = g[2:4] @ q[2:4]
        assert abs(dot) <= 1e-10 * (abs(g[2:4]) @ q[2:4])
        gradients.append(g)
        checks = slice8_stencils(sample, q, axes, i, evidence, "margin-"+name, patterns)
        errors = []
        for directions, ladder, allowance in checks:
            a = axes[directions[0]]
            exact = g @ a if len(directions) == 1 else a @ h @ axes[directions[1]]
            errors.append(abs(exact - ladder[-1, 0]) / allowance)
            assert errors[-1] <= 1, (name, directions, exact, ladder, allowance)
        evidence.observe(f"phase-margin/actions/{name}", worst_fraction=max(errors), g_weights=dot,
                         scaling=[abs(vs-v), max(abs(gs*scale-g)), np.max(abs(hs*np.outer(scale, scale)-h))])
    a, b = gradients[1:]
    evidence.observe("phase-margin/sum-grad", residual=(a+b).tolist())
    assert np.all(abs(a+b) <= 1e-10 * (abs(a)+abs(b)))


def refused(text: str, q: Any, status: str, phase: str, cause: str, row: int = 0, order: int = 0) -> None:
    with pytest.raises(RuntimeError) as error:
        read(text, q, row, order)
    assert str(error.value).startswith(f"epcsaft_phase_margin:{status}:{row}:{phase}: {cause}")


def test_record_support_and_input_precedence() -> None:
    model = held()
    def declare(start: Any) -> str:
        return phase_margin_asl_record(model, parent="liquid", trial="vapor", composition=start)
    with pytest.raises(_core.ParameterError, match="unknown phase margin components"):
        declare({"missing": 1.})
    with pytest.raises(_core.ParameterError, match="component-order"):
        declare([1.])
    with pytest.raises(_core.ParameterError, match="liquid or vapor"):
        phase_margin_asl_record(model, parent="solid", trial="vapor", composition=[1., 0., 0.])
    for start in ({}, {"water": 0.}, [-1., 0., 0.], [math.nan, 0., 0.]):
        with pytest.raises(_core.ParameterError, match="invalid_support"):
            declare(start)
    with pytest.raises(_core.ParameterError, match="charged_trial_support"):
        declare([.96, .02, .02])
    text = declare([1., 0., 0.])
    assert text == declare({"water": 1.})
    q = [298.15, 3000., .96, .02, .02]
    field = "7:support,1:1,1:0,"
    for other, status, cause in [
        ("7:support,1:1,1:1,", "charged_trial_support", "trial support contains ions"),
        ("7:support,1:1,1:3,", "invalid_support", "invalid support or amount at component 3"),
    ]:
        refused(text.replace(field, other), [-1., *q[1:]], status, "trial", cause, 2)
    refused(text, q, "inactive_support", "trial", "component 1 outside declared support", 2, 2)
    refused(text, [-1., *q[1:]], "invalid_input", "none", "expected positive finite T and P", 2)
    refused(text, [*q[:2], .9, .1, 0.], "invalid_input", "parent", "non-electroneutral composition")
    refused(text, [*q[:2], 0., .5, .5], "parent_support_absent", "parent", "zero parent fraction at component 0", 2)
    pure = neutral_model("water")
    water = phase_margin_asl_record(pure, parent="liquid", trial="vapor", composition=[1.])
    assert read(water, [*q[:2], 1.], 1)[0] == 1.


def test_branch_and_trial_refusals() -> None:
    model = methane_ethane()
    theta = model.active_parameter_values
    for parent, trial, p, status, phase, cause in [
        ("liquid", "liquid", 1e5, "returned_to_parent", "trial", "parent distance "),
        ("vapor", "liquid", 1e8, "parent_branch_mismatch", "parent", "requested=Vapor, returned=Liquid"),
        ("liquid", "vapor", 1e8, "trial_branch_mismatch", "trial", "requested=Vapor, returned=Liquid"),
    ]:
        text = phase_margin_asl_record(model, parent=parent, trial=trial, composition=(.2, .8))
        for row in range(3):
            refused(text, [150., p, .2, .8, *theta], status, phase, cause, row, row)
    ethane = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition={"ethane": 1.})
    refused(ethane, [150., 4e9, .99, .01, *theta], "trial_density_unavailable", "trial", "no stable density root")
    both = phase_margin_asl_record(model, parent="liquid", trial="vapor", composition=(.5, .5))
    refused(both, [150., 4e9, .01, .99, *theta], "parent_density_unavailable", "parent", "no stable density root")
    refused(both, [150., 1e5, 1., math.ulp(0.), *theta], "trial_support_lost", "trial", "InvalidAmounts")
    ids = ("methane", "ethane", "propane")
    pairs = {(a, b): 0. for a in ids for b in ids if a < b}
    ternary = Mixture(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", ids)], k_ij=pairs))
    trial_text = phase_margin_asl_record(ternary, parent="liquid", trial="vapor", composition=(.3, .7, 0.))
    refused(trial_text, [150., 1e7, .3, 1e-317, .7], "trial_unconverged", "trial", "stationarity residual ")


def test_ill_conditioned_derivative_keeps_value() -> None:
    # #723 C2 critical witness in the native stability_margin test.
    text = phase_margin_asl_record(neutral_model("C2"), parent="liquid", trial="liquid",
                                   composition=(.5+1.5e-6, .5-1.5e-6))
    q = [468.3269228816098, 6263253.226963902, .5, .5]
    value = read(text, q)[0]
    assert abs(value) <= 1e-10
    for order in (1, 2):
        refused(text, q, "ill_conditioned", "none", "condition=", order, order)
    assert read(text, q)[0] == value


def test_stationary_saddle_refusal() -> None:
    # Unnormalized stationary amounts from stability_margin::stationary_saddle,
    # bisected at x_water = 0.82557290202771, TPD/RT = 0.1797351120005421.
    text = phase_margin_asl_record(cross_model("C4"), parent="liquid", trial="liquid",
                                   composition=(.6897591371334825, .14573235663932424))
    refused(text, [298.15, 1e5, .31960, .68040], "trial_saddle", "trial", "NotPositiveDefinite")
