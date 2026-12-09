"""Trace ThermoML rows from released archive XML into native regression."""

from hashlib import sha256
from importlib import import_module
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

import pytest

from epcsaft import Mixture, Parameters, Pure, regression
from epcsaft.equilibrium import Amounts, Free, Phase, Pinned, Problem

ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "engine/tests/fixtures/thermoml"
PURE = FIXTURES / "pure-vapor-pressure.xml"
BINARY = FIXTURES / "methane-pentane-vle.xml"
PURE_SHA = "a2e9f14bf97873acc6518271d21c2766c09a17fc7e1a01f28e9933ba93b058a4"
BINARY_SHA = "032b5f7adc9812385fe7518d7cfb798a6c464ba6a9c9c51fd3bbb2b2c7ccc50c"


@pytest.fixture
def thermoml(monkeypatch: pytest.MonkeyPatch) -> Any:
    monkeypatch.syspath_prepend(str(ROOT))
    return import_module("data.tools.thermoml")


def test_pure_pressure_and_expanded_uncertainty(thermoml: Any) -> None:
    report = thermoml.read_thermoml(PURE, expected_sha256=PURE_SHA)
    assert report.sha256 == PURE_SHA
    assert len(report.ledger) == len(report.observations) == 7
    assert [(row.temperature.original_value, row.pressure.original_value, row.pressure.si_value)
            for row in report.observations] == [
        ("307.78", "9.47", 9470.0), ("312.5", "11.9", 11900.0), ("312.58", "11.9", 11900.0),
        ("313.15", "12.5", 12500.0), ("322", "17.4", 17400.0), ("358.33", "69.6", 69600.0),
        ("322.01", "479.5", 479500.0),
    ]
    row = report.observations[-1]
    assert (row.doi, row.series, row.point) == ("10.1016/j.fluid.2010.09.023", "5", 1)
    assert (row.components[0].compound_id, row.components[0].sample_id) == ("3", "1")
    assert row.components[0].names[0] == "butane"
    assert (row.temperature.index, row.pressure.index) == ("1", "1")
    assert row.temperature.uncertainty == ()
    assert row.pressure.original_unit == "kPa" and row.pressure.si_unit == "Pa"
    assert row.pressure.method == "Closed cell (Static) method"
    assert row.pressure.phase == ("Liquid",)
    uncertainty, = row.pressure.uncertainty
    assert (uncertainty.kind, uncertainty.assessment, uncertainty.original_value, uncertainty.si_value,
            uncertainty.confidence_percent, uncertainty.coverage_factor) == (
        "combined-expanded", "1", "3.22", 3220.0, "95", None,
    )
    params = Parameters.from_packets(ROOT / "data/packets", [("feos-gross-sadowski-2001/1", ["butane"])])
    observation, = row.native_observations(params, {"3": "butane"})
    expected = regression.saturation_pressure_observation(
        params, component="butane", T=322.01, observed=479500.0, form="log_ratio",
    )
    prediction = regression.predict(Pure(params), observation)
    assert observation.observed == expected.observed
    assert prediction.status == regression.ObservationStatus.Available
    assert prediction.value == regression.predict(Pure(params), expected).value


def test_binary_vle_preserves_phase_and_uses_native_observation(thermoml: Any) -> None:
    report = thermoml.read_thermoml(BINARY, expected_sha256=BINARY_SHA)
    assert len(report.ledger) == 21
    assert len(report.observations) == 14
    assert [(row.series, row.point, row.rejection) for row in report.ledger if row.rejection] == [
        ("3", point, "property 1: unsupported observable or composition basis 'Surface tension liquid-gas, N/m'")
        for point in range(1, 8)
    ]
    pressure = [row.pressure.si_value for row in report.observations if row.series == "4"]
    assert pressure == [1.1e6, 2.6e6, 5.1e6, 7.6e6, 10.1e6, 12.6e6, 14.2e6]
    vapor = [row for row in report.observations if row.series == "5"]
    assert [(row.liquid[0].si_value, row.vapor[0].si_value) for row in vapor] == [
        (0.048, 0.823), (0.101, 0.886), (0.181, 0.923), (0.263, 0.925),
        (0.351, 0.918), (0.430, 0.896), (0.501, 0.871),
    ]
    row = vapor[0]
    x, y = row.liquid[0], row.vapor[0]
    assert [(q.phase, q.role, q.index, q.compound_id, q.basis) for q in (x, y)] == [
        (("Liquid",), "variable", "1", "1", "mole-fraction"),
        (("Gas",), "property", "1", "1", "mole-fraction"),
    ]
    assert y.method == "Chromatography" and row.temperature.si_value == 313.15
    params = Parameters.from_packets(ROOT / "data/packets", [("feos-gross-sadowski-2001/1", ["methane", "pentane"])],
                                     k_ij={("methane", "pentane"): 0.0})
    observation, = row.native_observations(params, {"1": "methane", "2": "pentane"}, vapor_scale=0.01)
    problem = Problem(T=313.15, P=Free(), feed=Amounts({"methane": 0.048, "pentane": 0.952}),
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))])
    reference = regression.observation(params, "mole_fraction", problem, observed=0.823, phase="V",
                                       species=["methane"], form="difference", scale=0.01)
    model = Mixture(params)
    prediction = regression.predict(model, observation)
    assert observation.observed == 0.823
    assert prediction.status == regression.ObservationStatus.Available
    assert prediction.value == pytest.approx(regression.predict(model, reference).value, rel=1e-12)


@pytest.mark.parametrize(("mutation", "reason"), [
    ("index", "unknown nPropNumber=2"),
    ("duplicate", "duplicate numeric point in series"),
    ("prediction", "property 1: no measured method (None)"),
    ("x/y", "binary VLE requires liquid composition and observed pressure or vapor composition"),
    ("basis", "variable 1: unsupported observable or composition basis 'Mass fraction'"),
])
def test_thermoml_rejection_ledger(thermoml: Any, tmp_path: Path, mutation: str, reason: str) -> None:
    ns = {"": thermoml.NAMESPACE}
    root = ET.parse(BINARY).getroot()
    series = root.findall("PureOrMixtureData", ns)[-1]
    point = series.find("NumValues", ns)
    assert point is not None
    if mutation == "index":
        index = point.find("PropertyValue/nPropNumber", ns)
        assert index is not None
        index.text = "2"
    elif mutation == "duplicate":
        series.append(point)
    elif mutation == "prediction":
        method = series.find(".//eMethodName", ns)
        assert method is not None
        method.tag = f"{{{thermoml.NAMESPACE}}}Prediction"
    elif mutation == "x/y":
        var_phase, prop_phase = series.find(".//eVarPhase", ns), series.find(".//ePropPhase", ns)
        assert var_phase is not None and prop_phase is not None
        var_phase.text, prop_phase.text = prop_phase.text, var_phase.text
    else:
        basis = series.find(".//eComponentComposition", ns)
        assert basis is not None
        basis.text = "Mass fraction"
    path = tmp_path / "mutated.xml"
    ET.ElementTree(root).write(path, encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        thermoml.read_thermoml(path, expected_sha256=BINARY_SHA)
    report = thermoml.read_thermoml(path, expected_sha256=sha256(path.read_bytes()).hexdigest())
    rejected = [item for item in report.ledger if item.series == "5" and item.rejection is not None]
    assert rejected[0].rejection == reason
    assert rejected[0].point == (8 if mutation == "duplicate" else 1)
    assert "PropertyValue" in rejected[0].source_values_xml
    assert rejected[0].point not in {row.point for row in report.observations if row.series == "5"}


@pytest.mark.parametrize("pressure_kpa", ["1100", "3500"])
def test_thermoml_accounts_for_fixed_pressure_binary_vle(
    thermoml: Any, tmp_path: Path, pressure_kpa: str,
) -> None:
    ns = {"": thermoml.NAMESPACE}
    root = ET.parse(BINARY).getroot()
    series = root.findall("PureOrMixtureData", ns)[-1]
    constraint = ET.fromstring(f"""
        <Constraint xmlns="{thermoml.NAMESPACE}">
          <nConstraintNumber>2</nConstraintNumber>
          <ConstraintID><ConstraintType><ePressure>Pressure, kPa</ePressure></ConstraintType></ConstraintID>
          <nConstraintValue>{pressure_kpa}</nConstraintValue>
        </Constraint>
    """)
    series.insert(list(series).index(series.findall("Constraint", ns)[0]) + 1, constraint)
    path = tmp_path / "fixed-pressure.xml"
    ET.ElementTree(root).write(path, encoding="utf-8")
    report = thermoml.read_thermoml(path, expected_sha256=sha256(path.read_bytes()).hexdigest())
    assert not any(row.series == "5" for row in report.observations)
    assert [(row.point, row.rejection) for row in report.ledger if row.series == "5"] == [
        (point, f"fixed-pressure binary VLE at {pressure_kpa} kPa with specified liquid composition is unsupported "
                "by the native bubble-point observation")
        for point in range(1, 8)
    ]


def test_thermoml_rejects_variable_pressure_binary_vle_at_both_boundaries(
    thermoml: Any, tmp_path: Path,
) -> None:
    ns = {"": thermoml.NAMESPACE}
    root = ET.parse(BINARY).getroot()
    series = root.findall("PureOrMixtureData", ns)[-1]
    var_def = ET.fromstring(f"""
        <Variable xmlns="{thermoml.NAMESPACE}">
          <nVarNumber>2</nVarNumber>
          <VariableID><VariableType><ePressure>Pressure, kPa</ePressure></VariableType></VariableID>
        </Variable>
    """)
    series.insert(list(series).index(series.findall("Variable", ns)[-1]) + 1, var_def)
    for point in series.findall("NumValues", ns):
        var_val = ET.fromstring(f"""
            <VariableValue xmlns="{thermoml.NAMESPACE}">
              <nVarNumber>2</nVarNumber>
              <nVarValue>1100</nVarValue>
            </VariableValue>
        """)
        point.insert(list(point).index(point.findall("VariableValue", ns)[-1]) + 1, var_val)
    path = tmp_path / "variable-pressure.xml"
    ET.ElementTree(root).write(path, encoding="utf-8")
    report = thermoml.read_thermoml(path, expected_sha256=sha256(path.read_bytes()).hexdigest())
    assert not any(row.series == "5" for row in report.observations)
    assert [(row.point, row.rejection) for row in report.ledger if row.series == "5"] == [
        (point, "fixed-pressure binary VLE at 1100 kPa with specified liquid composition is unsupported "
                "by the native bubble-point observation")
        for point in range(1, 8)
    ]
    base_report = thermoml.read_thermoml(BINARY, expected_sha256=BINARY_SHA)
    base_row = next(row for row in base_report.observations if row.series == "5")
    pressure_var = thermoml.Quantity(
        "variable", "2", "Pressure, kPa", "1100", "kPa", 1.1e6, "Pa", (), None, None, None, (),
    )
    injected = thermoml.ObservationRow(
        base_row.doi, base_row.series, base_row.point, base_row.components,
        (*base_row.quantities, pressure_var), base_row.temperature, pressure_var,
        base_row.liquid, base_row.vapor,
    )
    params = Parameters.from_packets(
        ROOT / "data/packets", [("feos-gross-sadowski-2001/1", ["methane", "pentane"])],
        k_ij={("methane", "pentane"): 0.0},
    )
    with pytest.raises(ValueError, match="fixed-pressure binary VLE at 1100 kPa"):
        injected.native_observations(params, {"1": "methane", "2": "pentane"})


def test_thermoml_joins_reversed_property_values_by_index(thermoml: Any, tmp_path: Path) -> None:
    ns = {"": thermoml.NAMESPACE}
    root = ET.parse(BINARY).getroot()
    pressure_series, vapor_series = root.findall("PureOrMixtureData", ns)[-2:]
    vapor_definition = vapor_series.findall("Property", ns)[0]
    pressure_definition = pressure_series.findall("Property", ns)[0]
    pressure_definition.findall("nPropNumber", ns)[0].text = "2"
    vapor_series.insert(list(vapor_series).index(vapor_definition) + 1, pressure_definition)
    point, *remaining = vapor_series.findall("NumValues", ns)
    for extra in remaining:
        vapor_series.remove(extra)
    pressure_value = pressure_series.findall("NumValues/PropertyValue", ns)[0]
    pressure_value.findall("nPropNumber", ns)[0].text = "2"
    vapor_value = point.findall("PropertyValue", ns)[0]
    point.insert(list(point).index(vapor_value), pressure_value)
    root.remove(pressure_series)
    path = tmp_path / "reversed-properties.xml"
    ET.ElementTree(root).write(path, encoding="utf-8")
    report = thermoml.read_thermoml(path, expected_sha256=sha256(path.read_bytes()).hexdigest())
    row, = [row for row in report.observations if row.series == "5"]
    assert (row.pressure.index, row.pressure.si_value, row.pressure.si_unit) == ("2", 1.1e6, "Pa")
    vapor, = row.vapor
    assert (vapor.index, vapor.si_value, vapor.phase, vapor.compound_id) == ("1", 0.823, ("Gas",), "1")
