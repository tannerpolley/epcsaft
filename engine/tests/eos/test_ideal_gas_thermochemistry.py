"""Verify NASA/TP-2002-211556 and Zhang, Que and Chen ideal-gas records through the Engine."""

import json
import re
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R,
    IdealInterval,
    Pure,
    ThermochemistryPacket,
    ThermochemistryRecord,
    ThermochemistryStatus,
)
from tests.native_inputs import parameters
from tests.packets import PACKETS

NASA_PACKET = PACKETS / "nasa-glenn-2002-ideal-gas/1"
NASA_RECORDS = NASA_PACKET / "parameters/nasa9-records.json"
MEA_RECORDS = PACKETS / "zhang-2011-mea-ideal-gas-cp/1/parameters/ideal-gas-cp-polynomial-records.json"
P0 = 100000.0
T0 = 298.15

# NASA/TP-2002-211556 Table B1, Cp° in J/(mol K), ΔfH° in kJ/mol, S° in J/(mol K).
TABLE_B1 = {
    "hydrogen": (28.836, 0.000, 130.681),
    "methane": (35.691, -74.600, 186.371),
    "benzene": (81.935, 82.880, 269.159),
    "toluene": (103.280, 50.170, 320.188),
    "water": (33.588, -241.826, 188.829),
    "carbon-dioxide": (37.135, -393.510, 213.787),
    "nitrogen": (29.124, 0.000, 191.610),
    "oxygen": (29.378, 0.000, 205.149),
    "ammonia": (35.630, -45.940, 192.770),
    "methanol": (44.039, -200.940, 239.810),
    "ethanol": (65.309, -234.950, 280.593),
    "ethane": (52.501, -83.852, 229.221),
    "propane": (73.589, -104.680, 270.315),
    "butane": (98.657, -125.790, 309.881),
    "isobutane": (96.643, -134.990, 295.493),
    "pentane": (120.040, -146.760, 349.560),
    "hexane": (142.590, -166.920, 388.850),
}
GAS_NAMES = (
    "H2", "CH4", "C6H6", "C7H8", "H2O", "CO2", "N2", "O2", "NH3", "CH3OH",
    "C2H5OH", "C2H6", "C3H8", "C4H10,n-butane", "C4H10,isobutane", "C5H12,n-pentane", "C6H14,n-hexane",
)
APPENDIX_D_LOWER_200_K = {
    "C6H6", "C7H8", "C2H5OH", "C2H6", "C3H8", "C4H10,n-butane",
    "C4H10,isobutane", "C5H12,n-pentane", "C6H14,n-hexane",
}
# Every species has a 1000 K join. Four also join at 6000 K.
JOINS = [(species, 1000.0) for species in TABLE_B1] + [
    (species, 6000.0) for species in ("hydrogen", "carbon-dioxide", "nitrogen", "oxygen")
]


@pytest.fixture(scope="module")
def nasa() -> ThermochemistryPacket:
    return ThermochemistryPacket(NASA_RECORDS)


@pytest.fixture(scope="module")
def mea() -> ThermochemistryRecord:
    return ThermochemistryPacket(MEA_RECORDS).select(["monoethanolamine"])


def pure(record: ThermochemistryRecord) -> Pure:
    # A neutral PC-SAFT declaration suffices because ideal calorics are independent of the residual parameters.
    return Pure(parameters([(44.0, 1.0, 3.5, 150.0)]), thermochemistry=record)


def ideal_values(model: Pure, temperature: float) -> tuple[float | None, float | None, float | None]:
    state = model.state(temperature, rho=P0 / (R * temperature))
    return state.ideal_isobaric_heat_capacity, state.ideal_enthalpy, state.ideal_entropy


def compare_calorics(
    evidence: Any,
    check: str,
    model: tuple[float | None, float | None, float | None],
    expected: tuple[float | None, float | None, float | None],
    species: str,
    temperature: float,
) -> None:
    # One unit of the last printed digit in Table B1, also used at the source joins.
    comparisons = list(zip(("Cp", "H", "S"), model, expected, (0.001, 1.0, 0.001), strict=True))
    for quantity, actual, reference, atol in comparisons:
        evidence.compare(f"{check}/{quantity}", actual, reference, species=species, temperature_K=temperature,
                         pressure_Pa=P0, criterion={"atol": atol, "rtol": 0.0})
    for quantity, actual, reference, atol in comparisons:
        assert reference is not None and actual == pytest.approx(reference, abs=atol, rel=0), quantity


@pytest.mark.parametrize("species", TABLE_B1)
def test_nasa_table_b1(nasa: ThermochemistryPacket, evidence: Any, species: str) -> None:
    cp, h, s = TABLE_B1[species]
    compare_calorics(evidence, "Table B1", ideal_values(pure(nasa.select([species])), T0), (cp, h * 1000, s), species, T0)


@pytest.mark.parametrize(("species", "temperature"), JOINS)
def test_nasa_interval_joins(nasa: ThermochemistryPacket, evidence: Any, species: str, temperature: float) -> None:
    record = nasa.select([species])
    adjacent = [interval for interval in record.component_intervals[0] if temperature in (interval.lower, interval.upper)]
    left, right = adjacent
    models = [
        pure(ThermochemistryRecord(P0, [[IdealInterval(i.lower, i.upper, True, True, i.correlation)]]))
        for i in (left, right)
    ]
    lower, upper = (ideal_values(model, temperature) for model in models)
    compare_calorics(evidence, "PAC99 join", upper, lower, species, temperature)


def test_nasa_ordered_intervals_match_cea_excerpt() -> None:
    # Independently tokenize the source lines. The importer slices 16-column fields.
    lines = iter((NASA_PACKET / "sources/cea-thermo-inp-excerpt.txt").read_text().splitlines())
    document = json.loads(NASA_RECORDS.read_text())
    actual = [(s["species_id"], s["nasa_name"]) for s in document["species"]]
    assert actual == list(zip(TABLE_B1, GAS_NAMES, strict=True))
    for species in document["species"]:
        name = next(lines).split()[0]
        assert species["nasa_name"] == name
        count = int(next(lines).split()[0])
        expected = []
        for index in range(count):
            lower, upper = map(float, re.findall(r"\d+\.\d{3}", next(lines))[:2])
            coefficients = re.findall(r"[-+]?\d\.\d+D[+-]\d{2}", next(lines) + next(lines))
            interval = {"lower_K": lower, "upper_K": upper,
                        "coefficients": [float(value.replace("D", "E")) for value in coefficients]}
            if index == 0 and name in APPENDIX_D_LOWER_200_K:
                interval.update(lower_K=200.0, cea_2021_distribution_lower_K=lower)
            expected.append(interval)
        assert species["intervals"] == expected, name
    assert next(lines, None) is None


def test_nasa_hda_records_are_carried_over() -> None:
    old = json.loads((PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json").read_text())
    actual = json.loads(NASA_RECORDS.read_text())
    assert actual["species"][:4] == old["species"]


@pytest.mark.parametrize(("temperature", "expected"), [
    (284.0, 81.69), (298.15, 84.54), (400.0, 103.63), (700.0, 146.91), (999.0, 174.70),
])
def test_zhang_table_3_cp(mea: ThermochemistryRecord, evidence: Any, temperature: float, expected: float) -> None:
    cp, *_ = ideal_values(pure(mea), temperature)
    evidence.compare("Zhang Table 3/Cp", cp, expected, temperature_K=temperature, criterion={"atol": 0.01, "rtol": 0.0})
    assert cp == pytest.approx(expected, abs=0.01, rel=0)


@pytest.mark.application
def test_mea_sensible_reference(mea: ThermochemistryRecord, evidence: Any) -> None:
    _, h, s = ideal_values(pure(mea), T0)
    evidence.compare("MEA reference/p", mea.standard_pressure, P0, temperature_K=T0)
    evidence.compare("MEA reference/H", h, 0.0, temperature_K=T0, pressure_Pa=P0)
    evidence.compare("MEA reference/S", s, 0.0, temperature_K=T0, pressure_Pa=P0)
    assert (mea.standard_pressure, h, s) == (P0, 0.0, 0.0)


def test_mea_sensible_enthalpy_increment(mea: ThermochemistryRecord, evidence: Any) -> None:
    model = pure(mea)
    _, h0, _ = ideal_values(model, T0)
    _, h400, _ = ideal_values(model, 400.0)
    assert h400 is not None and h0 is not None
    # Integral of the published cubic from 298.15 K to 400 K.
    evidence.compare("Zhang Table 3/dH", h400 - h0, 9603.6, temperature_K=400.0, reference_temperature_K=T0,
                     criterion={"atol": 1.0, "rtol": 0.0})
    assert h400 - h0 == pytest.approx(9603.6, abs=1.0, rel=0)


@pytest.mark.parametrize("temperature", [283.0, 1000.0])
@pytest.mark.application
def test_zhang_table_3_open_bounds(mea: ThermochemistryRecord, temperature: float) -> None:
    state = pure(mea).state(temperature, rho=P0 / (R * temperature))
    assert state.thermochemistry_status == ThermochemistryStatus.OutsideInterval
    assert state.ideal_isobaric_heat_capacity is None
