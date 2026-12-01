"""Native recovery from Clapeyron pressure and density at three temperatures."""
from typing import Any

import pytest

from epcsaft import Parameters, regression
from epcsaft import equilibrium as eq
from tests.eos.test_dipolar import _document as dipolar_document
from tests.eos.test_neutral_properties import new_rows
from tests.equilibrium.test_neutral_coexistence import INPUTS, SCRIPTS, SOLVED
from tests.native_inputs import budget, same


@pytest.mark.parametrize("case", ("water", "C5"))
def test_neutral_saturation_parameter_recovery(case: str, evidence: Any) -> None:
    families: list[tuple[str, object]]
    if case == "water":
        component = "water"
        document = SCRIPTS["document"](INPUTS["models"]["C4"], {"case": "C4"})
        document["components"] = [record for record in document["components"] if record["component_id"] == component]
        document["pairs"] = []
        document["topology"]["sites"] = [s for s in document["topology"]["sites"] if s["component_id"] == component]
        [edge] = [e for e in document["topology"]["edges"] if e["endpoint_a"]["component_id"] ==
                  e["endpoint_b"]["component_id"] == component]
        document["topology"]["edges"] = [edge]
        site_pair = ((component, "a"), (component, "b"))
        coefficients = [edge["energy_over_k"], edge["volume"]]
        families = [("association_energy_over_k", site_pair), ("association_volume", site_pair)]
        printed_digits = (1, 6)
    else:
        component = "acetone"
        document = dipolar_document((component,), True)
        families = [("segment_diameter", component), ("dispersion_energy_over_k", component)]
        coefficients = [next(row for row in document["components"][0]["coefficients"] if row["family"] == family)
                        for family, _ in families]
        printed_digits = (4, 2)
    truth = [c["value"]["magnitude"] for c in coefficients]
    for coefficient, value in zip(coefficients, truth, strict=True):
        coefficient["value"]["magnitude"] = 1.02 * value
    start = Parameters.from_mapping(document, components=(component,))
    coordinates = [regression.coordinate(start, [(family, target, 1.)], origin=value, scale=value)
                   for (family, target), value in zip(families, truth, strict=True)]
    observations: list[regression.Observation] = []
    for rows in new_rows(case, "saturation").values():
        values = {r["quantity"]: float(r["value"]) for r in rows if r["package"] == "Clapeyron"
                  and (r["quantity"] == "pressure" or r["quantity"] == "rho" and r["phase"] == "liquid")}
        T = float(rows[0]["temperature_K"])
        problem = eq.Problem(T=T, P=eq.Free(values["pressure"]), feed=eq.Amounts({component: 1.}),
                             phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.))])
        observations.extend((
            regression.observation(start, "pressure", problem, observed=values["pressure"], form="log_ratio"),
            regression.observation(start, "phase_density", problem, observed=values["rho"], form="log_ratio",
                                   phase="L", mass_basis=False),
        ))
    result = regression.fit(start, coordinates, observations, controls=budget())
    evidence.observe(f"{case}/fit", status=result.status, physical=result.physical, residuals=result.residuals)
    assert result.usable, result.status
    for i, (value, target, digits) in enumerate(zip(result.physical, truth, printed_digits, strict=True)):
        same(evidence, f"{case}/fit/parameter/{i}", value, target, .5 * 10**-digits, 0.)
    for i, residual in enumerate(result.residuals):
        same(evidence, f"{case}/fit/log-ratio/{i}", residual, 0., SOLVED, 0.)


@pytest.mark.release
def test_park_hydrogen_benzene_bubble_pressure_fit(evidence: Any) -> None:
    import csv

    from epcsaft import Mixture
    from tests.packets import PACKETS

    names = ("hydrogen", "benzene")
    pair = ("hydrogen", "benzene")
    observations_path = PACKETS / "hydrogen-binary-vle/2/observations/rows.csv"
    with observations_path.open() as source:
        rows = [r for r in csv.DictReader(source) if r["source_key"] == "park1996"]
    training = [row for row in rows if float(row["T_K"]) != 373.2]
    holdout = [row for row in rows if float(row["T_K"]) == 373.2]
    assert len(training) == 12 and len(holdout) == 6

    def parameters(kij: float) -> Parameters:
        return Parameters.from_packets(PACKETS, [("hda-pc-saft/1", names)], k_ij={pair: kij})

    def observation(p: Parameters, row: dict[str, str]) -> Any:
        x, P, T = map(float, (row["x_H2"], row["P_Pa"], row["T_K"]))
        problem = eq.bubble_point(T=T, liquid=eq.Phase("L", kind="liquid"),
                                 feed=eq.MoleFractions({"hydrogen": x, "benzene": 1-x}))
        problem.P = eq.Free(P)
        # Park et al. Table 1 pressure accuracy, adopted in the hydrogen-pair study.
        return regression.observation(p, "pressure", problem, observed=P, form="difference", scale=60000.)

    endpoints = []
    for kij in (-.1, 0.):
        p = parameters(kij)
        chart = [regression.coordinate(p, [("k_ij", pair, 1.)], origin=0., scale=.1, bounds=(-.2,.2))]
        # Resolve the stationary point of the nonzero-residual data fit.
        controls = regression.FitControls(maximum_iterations=100, maximum_elapsed_time_seconds=600.,
                                          function_tolerance=1e-16, gradient_tolerance=1e-10, parameter_tolerance=1e-14)
        result = regression.fit(p, chart, [observation(p, row) for row in training], controls=controls)
        evidence.observe("hydrogen/benzene/fit", start=kij, fitted=result.physical,
                         residuals=result.residuals, gradient=result.covariance.projected_gradient_norm)
        assert result.usable and not result.covariance.active_bounds
        endpoints.append(result.physical[0])
        assert result.covariance.projected_gradient_norm < 1e-6
    same(evidence, "hydrogen/benzene/k_ij", endpoints[0], endpoints[1], 0., SOLVED)
    p = parameters(endpoints[0])
    model = Mixture(p)
    for row in holdout:
        computed = regression.predict(model, observation(p,row))
        assert computed.status == regression.ObservationStatus.Available
        evidence.observe(row["row_id"], model=computed.value, reference=float(row["P_Pa"]), unit="Pa")
