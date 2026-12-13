"""Active polar support and the inverse map from native slots to source records."""
from copy import deepcopy
from typing import Any

import pytest

from epcsaft import ActiveParameter, ParameterError, ParameterFamily, Parameters, Pure, regression
from epcsaft.parameters import document_mapping
from tests.eos.test_parameter_document import packet
from tests.native_inputs import budget


@pytest.mark.parametrize(("source", "name", "family"), [
    ("gross-vrabec-2006/1", "acetone", "dipole_moment"),
    ("gross-2005/1", "carbon-dioxide", "quadrupole_moment"),
    ("figiel-yu-held-2025/4", "water", "sigma_term_amplitude"),
])
def test_fitted_record(source: str, name: str, family: str) -> None:
    document = packet(source)
    truth = Parameters.from_mapping(document, components=[name])

    def record(doc: dict[str, Any]) -> Any:
        if family == "sigma_term_amplitude":
            correlation = next(c for c in doc["correlations"] if c["family"] == "segment_diameter" and c["component_id"] == name)
            return correlation["terms"][1]["amplitude"]
        component = next(c for c in doc["components"] if c["component_id"] == name)
        return next(c for c in component["coefficients"] if c["family"] == family)

    selected = record(document)
    target = selected["identity"] if family == "sigma_term_amplitude" else name
    original = selected["value"]["magnitude"]
    selected["value"]["magnitude"] = original + 0.1
    start = Parameters.from_mapping(document, components=[name])
    active = regression.active_parameter(start, family, target)
    assert Pure(start, active_parameters=[active]).active_parameter_values == [original + 0.1]
    coordinate = regression.coordinate(start, [(family, target, 1.0)], origin=original, scale=0.5,
                                       bounds=(original - 0.5, original + 0.5))
    row = regression.density(truth, 280.0, 6e6, {name: 1.0}, phase="liquid", observed=1.0,
                             form="difference", scale=1.0, mass_basis=False)
    observed = regression.predict(Pure(truth), row).value
    assert observed is not None
    row.observed = observed
    result = regression.fit(start, [coordinate], [row], controls=budget())
    assert result.status == "converged" and result.usable
    assert result.physical[0] == pytest.approx(original, rel=1e-6)
    expected = deepcopy(document)
    record(expected)["value"]["magnitude"] = result.physical[0]
    exported = document_mapping(regression.fitted_parameters(start, result))
    assert exported == expected
    reloaded = Parameters.from_mapping(exported, components=[name])
    assert Pure(reloaded, active_parameters=[active]).active_parameter_values == result.physical


@pytest.mark.parametrize(("source", "name", "family"), [
    ("gross-vrabec-2006/1", "acetone", "dipole_moment"),
    ("gross-2005/1", "carbon-dioxide", "quadrupole_moment"),
])
def test_polar_support(source: str, name: str, family: str) -> None:
    document = packet(source)
    parameters = Parameters.from_mapping(document, components=[name])
    active = regression.active_parameter(parameters, family, name)
    other = "quadrupole_moment" if family == "dipole_moment" else "dipole_moment"
    with pytest.raises(ParameterError, match="undeclared"):
        Pure(parameters, active_parameters=[regression.active_parameter(parameters, other, name)])
    for coefficient, bounds in [(1.0, (0.0, 6.0)), (-2.0, (-3.0, 0.0)), (-2.0, (-3.0, 1.0))]:
        q = regression.coordinate(parameters, [(family, name, coefficient)], origin=2.0 / coefficient,
                                  scale=1.0, bounds=bounds)
        with pytest.raises(ParameterError, match="lower bound"):
            regression.evaluate_coordinates(parameters, [q], [0.0], [])
    q = regression.coordinate(parameters, [(family, name, -2.0)], origin=-1.0, scale=1.0, bounds=(-3.0, -0.5))
    assert regression.evaluate_coordinates(parameters, [q], [0.0], []).physical == [2.0]
    for key in ("moment", "count"):
        doc = deepcopy(document)
        component = next(c for c in doc["components"] if c["component_id"] == name)
        slot = next(c for c in component["coefficients"] if c["family"] == family.replace("moment", key))
        slot["value"]["magnitude"] = 0.0
        fixed = Parameters.from_mapping(doc, components=[name])
        with pytest.raises(ParameterError, match=f"polar {key} must be positive"):
            Pure(fixed, active_parameters=[active])
        with pytest.raises(ParameterError, match=f"polar {key} must be positive"):
            regression.evaluate_coordinates(fixed, [q], [0.0], [])


def test_amplitude_requires_the_declared_term() -> None:
    p = Parameters.from_mapping(packet("gross-2005/1"), components=["carbon-dioxide"])
    with pytest.raises(ParameterError, match="unknown diameter amplitude"):
        regression.active_parameter(p, "sigma_term_amplitude", "carbon-dioxide")
    with pytest.raises(ParameterError, match="declared diameter term"):
        Pure(p, active_parameters=[ActiveParameter(ParameterFamily.SigmaTermAmplitude, [0])])
    with pytest.raises(ParameterError, match="unknown parameter family"):
        regression.active_parameter(p, "sigma_term_exponent", "carbon-dioxide")
