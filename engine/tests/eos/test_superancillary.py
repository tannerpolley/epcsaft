"""Installed Python transport for a caller-owned pure-fluid interpolant."""
import math

import pytest

from epcsaft import DomainWarning, Parameters, Pure, Superancillary, equilibrium
from epcsaft._core import SuperancillaryQueryCause, SuperancillaryStop
from tests.packets import parameters_json


@pytest.mark.parametrize(("packet", "version", "component", "lower", "upper"), [
    ("feos-gross-sadowski-2002", 1, "water", 550.0, 575.0),
    ("feos-gross-sadowski-2002", 1, "ethanol", 430.0, 455.0),
    ("mea-co2-h2o-nine-species-estimation", 5, "monoethanolamine", 550.0, 575.0),
    ("gross-2005", 1, "carbon-dioxide", 240.0, 265.0),
])
@pytest.mark.filterwarnings("ignore:.*mea-.*:epcsaft.DomainWarning")
def test_superancillary_packet(packet: str, version: int, component: str, lower: float, upper: float) -> None:
    model = Pure(Parameters.from_json(parameters_json(packet, version), components=[component]))
    interpolate = model.build_superancillary(lower, upper)
    t = lower + (upper - lower) * 0.382
    compiled = equilibrium.compile_problem(model, model.saturation(t))
    expected = compiled.solve_saturation()
    del model, compiled

    assert expected.success and expected.pressure is not None
    assert isinstance(interpolate, Superancillary)
    assert interpolate.stop == SuperancillaryStop.RequestedLimit, interpolate.stop_reason
    domain = interpolate.domain
    assert domain is not None
    assert (domain.T_min, domain.T_max) == (lower, upper)
    assert max(interpolate.observed_errors.combined) <= 1e-12
    assert interpolate.build_stats.driver_solves > interpolate.build_stats.validation_points > 0
    point = interpolate.at_temperature(t)
    assert point.cause == SuperancillaryQueryCause.Available and point.value is not None
    assert point.value.rho_L == interpolate.rho_L(t) == pytest.approx(expected.molar_densities[0], rel=1e-12, abs=0.0)
    assert point.value.rho_V == interpolate.rho_V(t) == pytest.approx(expected.molar_densities[1], rel=1e-12, abs=0.0)
    assert point.value.P_sat == interpolate.P_sat(t) == pytest.approx(expected.pressure, rel=1e-12, abs=0.0)
    inverse = interpolate.temperature_at_pressure(expected.pressure)
    assert inverse.cause == SuperancillaryQueryCause.Available
    assert inverse.value == interpolate.T_sat(expected.pressure) == pytest.approx(t, rel=1e-12, abs=0.0)

    for outside in (math.nan, math.nextafter(lower, 0.0), math.nextafter(upper, math.inf), domain.T_critical):
        refused = interpolate.at_temperature(outside)
        assert refused.value is None and refused.cause == SuperancillaryQueryCause.OutsideCertifiedDomain
        assert interpolate.rho_L(outside) is None
        assert interpolate.rho_V(outside) is None
        assert interpolate.P_sat(outside) is None
    for outside in (math.nan, math.nextafter(domain.P_min, 0.0), math.nextafter(domain.P_max, math.inf)):
        refused_pressure = interpolate.temperature_at_pressure(outside)
        assert refused_pressure.value is None and refused_pressure.cause == SuperancillaryQueryCause.OutsideCertifiedDomain
        assert interpolate.T_sat(outside) is None


def test_superancillary_unresolved_reference() -> None:
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 4), components=["propane"]))
    with pytest.raises(ValueError, match="finite"):
        model.build_superancillary(300.0, 299.0)
    result = model.build_superancillary(300.0, tolerance=1e-17)
    assert result.domain is None
    assert result.stop == SuperancillaryStop.UnresolvedReference
    assert "reference uncertainty" in result.stop_reason
    assert result.P_sat(300.0) is None


def test_superancillary_reports_packet_domain_violations() -> None:
    model = Pure(Parameters.from_json(
        parameters_json("mea-co2-h2o-nine-species-estimation", 5),
        components=["monoethanolamine"],
    ))
    with pytest.warns(DomainWarning):
        interpolate = model.build_superancillary(550.0, 575.0)
    assert interpolate.stop == SuperancillaryStop.RequestedLimit
    assert interpolate.domain is not None
    assert (interpolate.domain.T_min, interpolate.domain.T_max) == (550.0, 575.0)
    assert max(interpolate.observed_errors.combined) <= 1e-12
    violations = interpolate.domain_violations
    assert violations is not None and len(violations) > 0
    for row_index, expected_t in ((0, 550.0), (1, 575.0)):
        row_items = [item for item in violations if item.row == row_index]
        temp_bounds = {(item.value, item.bound) for item in row_items if item.variable == "temperature"}
        press_bounds = {item.bound for item in row_items if item.variable == "pressure"}
        assert (expected_t, 393.15) in temp_bounds
        assert 300000.0 in press_bounds

    in_domain = Pure(Parameters.from_json(
        parameters_json("feos-gross-sadowski-2002", 1),
        components=["water"],
    )).build_superancillary(550.0, 575.0)
    assert in_domain.domain_violations is None
