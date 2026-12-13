"""#466 A6. Manufactured independent QQ and DQ coordinates, no fitted-data claim."""
from copy import deepcopy
from typing import Any

import pytest

from epcsaft import (GAS_CONSTANT_J_PER_MOL_K as R, DensityActionDirection, Mixture, ParameterActionDirection,
                     ParameterError, Parameters, PropertyObservable, regression)
from epcsaft.parameters import document_mapping
from tests.eos.test_multipole_mixtures import D, GROSS, Q, QQ, coefficient, document, gross, modified_binary, select
from tests.native_inputs import budget
from tests.regression.test_temperature_laws import _law

T, RHO, X = 330., 5000., [.35, .25, .40]
TARGETS = (("k_ij_qq", GROSS), ("k_ij_mu_q", (GROSS[0], "D")))


def ternary(qq: float, dq: float) -> dict[str, Any]:
    doc = gross(0.)
    doc["components"] += document(D)["components"]
    doc["pairs"] += [{"component_id_a": a, "component_id_b": "D",
                      "coefficients": [coefficient(a + "/D", "k_ij", 0.)]} for a in GROSS]
    doc["pairs"][0]["coefficients"] = [{"family": "k_ij", **_law("k01")}, coefficient("QQ", "k_ij_qq", qq)]
    doc["pairs"][1]["coefficients"].append(coefficient("DQ", "k_ij_mu_q", dq))
    return doc


def test_explicit_zero_transposition_and_dispersion() -> None:
    doc = select(gross(0.), QQ)
    doc["pairs"][0]["coefficients"].append(coefficient("pair", "k_ij_qq", 0.))
    p = Parameters.from_mapping(doc)
    active = regression.active_parameter(p, "k_ij_qq", GROSS[::-1])
    model = Mixture(p, active_parameters=[active])
    assert model.active_parameter_values == [0.]
    assert model.state(240., rho=15000., x=[.7, .3]).dipolar == pytest.approx(-.34307990637160435, rel=1e-10)
    doc = ternary(.08, -.04)
    start = Mixture(Parameters.from_mapping(doc)).state(T, rho=RHO, x=X)
    for pair in doc["pairs"]:
        pair["component_id_a"], pair["component_id_b"] = pair["component_id_b"], pair["component_id_a"]
    p = Parameters.from_mapping(doc, components=["D", *GROSS[::-1]])
    reordered = Mixture(p, active_parameters=[regression.active_parameter(p, k, ids[::-1]) for k, ids in TARGETS])
    assert reordered.active_parameter_values == [.08, -.04]
    assert reordered.state(T, rho=RHO, x=X[::-1]).dipolar == pytest.approx(start.dipolar, rel=1e-10)
    doc["pairs"][0]["coefficients"][0]["temperature_law"]["terms"][0]["coefficient"]["value"]["magnitude"] += .1
    doc["pairs"][1]["coefficients"].append(coefficient("DQ", "l_ij", .02))
    end = Mixture(Parameters.from_mapping(doc)).state(T, rho=RHO, x=X)
    assert start.dipolar.hex() == end.dipolar.hex() and start.dispersion != end.dispersion


@pytest.mark.parametrize("index", [0, 1])
def test_exact_pair_response_and_fit(index: int, evidence: Any) -> None:
    family, target = TARGETS[index]
    truth = (.08, -.04)[index]

    def inputs(k: float) -> Parameters:
        return Parameters.from_mapping(ternary(0., k) if index else ternary(k, 0.))

    start = inputs(0.)
    active = regression.active_parameter(start, family, target[::-1])
    model = Mixture(start, active_parameters=[active])
    parameter = ParameterActionDirection(active.family, active.indices, 1.)
    action = model.density_actions(T, RHO, x=X, observables=[PropertyObservable.Pressure, PropertyObservable.LogFugacityCoefficient],
                                   directions=[DensityActionDirection(0., 0., [0.] * 3, [parameter])])
    pressure = model.state(T, rho=RHO, x=X).pressure
    row = regression.density(start, T, pressure, dict(zip(start.component_ids, X, strict=True)), phase="vapor",
                             observed=RHO, form="difference", scale=1., mass_basis=False)
    observed = regression.predict(Mixture(inputs(truth)), row).value
    assert observed is not None and observed != RHO
    row.observed = observed
    dp, *dphi = [r.action for r in action.results]
    assert dp is not None and all(v is not None for v in dphi)
    # Euler identity at fixed T,rho: sum(x ln phi) = a + Z - 1 - ln Z.
    df = sum(x*v for x, v in zip(X, dphi, strict=True) if v is not None) + dp * (1/pressure - 1/(RHO*R*T))
    drho, = regression.differentiate(model, row).value

    def values(k: float) -> list[float]:
        perturbed = Mixture(inputs(k))
        state = perturbed.state(T, rho=RHO, x=X)
        density = regression.predict(perturbed, row).value
        assert state.log_fugacity_coefficient is not None and density is not None
        return [state.dipolar, state.pressure, *(float(v) for v in state.log_fugacity_coefficient if v is not None), density]

    # Independently rebuilt records and pressure roots. Native multipole checks
    # also test -B a(a-2b)/(a-b)^2 directly for both signs and zero.
    slopes = []
    for h in (.004, .002, .001):
        slopes.append([(a-b)/(2*h) for a, b in zip(values(h), values(-h), strict=True)])
    for exact, a, b, c in zip([df, dp, *dphi, drho], *slopes, strict=True):
        coarse, fine = (4*b-a)/3, (4*c-b)/3
        assert abs(coarse - fine) < 1e-7 * abs(fine)
        assert exact == pytest.approx(fine, rel=1e-7, abs=0)
    coordinate = regression.coordinate(start, [(family, target, 1.)], origin=0., scale=.04, bounds=(-.2, .2))
    fit = regression.fit(start, [coordinate], [row], controls=budget())
    assert fit.usable and fit.status == "converged", fit.message
    assert fit.physical == pytest.approx([truth], rel=1e-6, abs=0)
    rebuilt = regression.fitted_parameters(start, fit)
    exported = document_mapping(rebuilt)
    assert exported == document_mapping(inputs(fit.physical[0]))
    reread = Mixture(Parameters.from_mapping(exported), active_parameters=[active])
    assert reread.active_parameter_values[0].hex() == fit.physical[0].hex()
    assert reread.state(T, rho=RHO, x=X).pressure.hex() == Mixture(rebuilt).state(T, rho=RHO, x=X).pressure.hex()
    assert fit.optimizer_jacobian[0] == pytest.approx(.04 * regression.differentiate(reread, row).value[0], rel=1e-10, abs=0)
    evidence.observe(f"multipole/{family}", recovered=fit.physical[0], predicted_density=observed,
                     density_derivative=drho, polar_derivative=df, pressure_derivative=dp)


@pytest.mark.parametrize("family", ["k_ij_qq", "k_ij_mu_q"])
def test_reject_unavailable_and_malformed_pair(family: str) -> None:
    doc = modified_binary(0., 0.)
    pair = doc["pairs"][0]
    record = next(c for c in pair["coefficients"] if c["family"] == family)
    pair["coefficients"].remove(record)
    p = Parameters.from_mapping(doc)
    with pytest.raises(ParameterError, match="undeclared polar pair"):
        Mixture(p, active_parameters=[regression.active_parameter(p, family, GROSS)])
    pair["coefficients"].append(record)
    reverse = {"component_id_a": GROSS[1], "component_id_b": GROSS[0], "coefficients": [deepcopy(record)]}
    doc["pairs"].append(reverse)
    with pytest.raises(ParameterError, match="duplicate"):
        Parameters.from_mapping(doc)
    reverse["component_id_b"] = GROSS[1]
    with pytest.raises(ParameterError, match="invalid component pair"):
        Parameters.from_mapping(doc)
    doc["pairs"].pop()
    for bad in ({"value": {"magnitude": .1, "unit": "kelvin"}}, {"reciprocal_temperature_slope": 1.},
                {"temperature_law": _law("k01")["temperature_law"]}, {"value": {"magnitude": float("inf"), "unit": "dimensionless"}}):
        pair["coefficients"][-1] = {**record, **bad}
        with pytest.raises(ParameterError, match="unit|constant|k_ij"):
            Mixture(Parameters.from_mapping(doc))
    wrong = document(D, Q) if family == "k_ij_qq" else gross(0.)
    wrong["pairs"][0]["coefficients"].append(record)
    with pytest.raises(ParameterError, match=family):
        Mixture(Parameters.from_mapping(wrong))
