"""Selection by source identity across components and permittivity term kinds."""
from copy import deepcopy
from typing import Any

import pytest

from epcsaft import ActiveParameter, Mixture, ParameterError, ParameterFamily, Parameters, Pure, regression
from epcsaft.parameters import document_mapping
from tests.eos.test_parameter_document import packet
from tests.native_inputs import aqueous_electrolyte, budget

FAMILY = "permittivity_term_coefficient"
IONS = ("sodium-cation", "chloride-anion")


def correlation(document: dict[str, Any], name: str) -> Any:
    return next(c for c in document["correlations"] if c["family"] == "relative_permittivity" and c["component_id"] == name)


def test_fitted_permittivity_terms() -> None:
    document = packet("figiel-yu-held-2025/4")
    components = ("water", *IONS, "methanol")
    for name in ("methanol", "water"):
        correlation(document, name).update(
            form="constant-plus-polynomial-and-reciprocal-in-temperature",
            reference_temperature={"magnitude": 300.0, "unit": "kelvin"},
            terms=[
                {"power": 0, "coefficient": {"identity": f"{name}/offset", "value": {"magnitude": 1.0, "unit": "dimensionless"}}},
                {"power": 1, "coefficient": {"identity": f"{name}/slope", "value": {"magnitude": -0.1, "unit": "1 / kelvin"}}},
            ],
            reciprocal_temperature_coefficient={"identity": f"{name}/b", "value": {"magnitude": 600.0, "unit": "kelvin"}},
        )
    truth = Parameters.from_mapping(document, components=components)
    source = deepcopy(document)
    correlation(source, "water")["reciprocal_temperature_coefficient"]["value"]["magnitude"] = 900.0
    correlation(source, "methanol")["terms"][1]["coefficient"]["value"]["magnitude"] = -0.15
    start = Parameters.from_mapping(source, components=components)
    coordinates = [regression.coordinate(start, [(FAMILY, target, 1.0)], origin=origin, scale=scale)
                   for target, origin, scale in (("water/b", 600.0, 300.0), ("methanol/slope", -0.1, 0.1))]
    rows = []
    for temperature in (300.0, 310.0, 320.0):
        row = regression.electrolyte(truth, "bulk_relative_permittivity", temperature, 1e5,
            {"water": 0.7, "methanol": 0.28, IONS[0]: 0.01, IONS[1]: 0.01},
            ions=IONS, stoichiometry=(1, 1), molality=0.0, observed=1.0, form="difference", scale=1.0)
        value = regression.predict(Mixture(truth), row).value
        assert value is not None
        row.observed = value
        rows.append(row)
    result = regression.fit(start, coordinates, rows, controls=budget())
    assert result.status == "converged" and result.usable and result.covariance.rank == 2
    assert result.physical == pytest.approx([600.0, -0.1], rel=1e-6)
    expected = deepcopy(source)
    correlation(expected, "water")["reciprocal_temperature_coefficient"]["value"]["magnitude"] = result.physical[0]
    correlation(expected, "methanol")["terms"][1]["coefficient"]["value"]["magnitude"] = result.physical[1]
    exported = document_mapping(regression.fitted_parameters(start, result))
    assert exported == expected
    reloaded = Parameters.from_mapping(exported, components=components)
    active = [regression.active_parameter(reloaded, FAMILY, key) for key in ("water/b", "methanol/slope", "water/offset")]
    assert Mixture(reloaded, active_parameters=active).active_parameter_values == [*result.physical, 1.0]


def test_unconsumed_permittivity_terms() -> None:
    document = packet("figiel-yu-held-2025/4")
    correlation(document, "water").update(
        form="constant-plus-polynomial-in-temperature", reference_temperature={"magnitude": 300.0, "unit": "kelvin"},
        terms=[{"power": 1, "coefficient": {"identity": "slope", "value": {"magnitude": -0.1, "unit": "1 / kelvin"}}}],
    )
    neutral = Parameters.from_mapping(document, components=["water"])
    with pytest.raises(ParameterError, match="not consumed"):
        Pure(neutral, active_parameters=[regression.active_parameter(neutral, FAMILY, "slope")])
    with pytest.raises(ParameterError, match="unknown permittivity coefficient"):
        regression.active_parameter(neutral, FAMILY, "water")
    with pytest.raises(ParameterError, match="declared permittivity term"):
        Pure(neutral, active_parameters=[ActiveParameter(ParameterFamily.PermittivityTermCoefficient, [1])])
    ions = aqueous_electrolyte((FAMILY, (0, 1, 1), 0.02, "1 / kelvin"))
    with pytest.raises(ParameterError, match="not consumed"):
        Mixture(ions, active_parameters=[ActiveParameter(ParameterFamily.PermittivityTermCoefficient, [0])])
    coordinate = regression.coordinate(neutral, [(FAMILY, "slope", 1.0)], origin=-0.1, scale=0.1)
    with pytest.raises(ParameterError, match="not consumed"):
        regression.evaluate_coordinates(neutral, [coordinate], [0.0], [])
