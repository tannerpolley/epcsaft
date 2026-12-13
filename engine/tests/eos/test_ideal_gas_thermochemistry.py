"""Verify NASA/TP-2002-211556 and Zhang, Que and Chen ideal-gas records through the Engine."""

import csv
import json
import math
import re
from collections import Counter
from itertools import pairwise
from pathlib import Path
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R,
    DensityActionDirection,
    IdealCorrelation,
    IdealOscillatorSum,
    IdealPolynomial,
    IdealScaledPolynomial,
    PressureActionDirection,
    PropertyActionStatus,
    PropertyObservable,
    _core,
    IdealInterval,
    Mixture,
    ParameterError,
    Parameters,
    Pure,
    ThermochemistryPacket,
    ThermochemistryRecord,
    ThermochemistryStatus,
    equilibrium as eq,
)
from tests.native_inputs import parameters, same
from tests.packets import PACKETS

NASA_PACKET = PACKETS / "nasa-glenn-2002-ideal-gas/1"
NASA_RECORDS = NASA_PACKET / "parameters/nasa9-records.json"
CEA_GAS = NASA_PACKET.with_name("2")
CEA_GAS_RECORDS = CEA_GAS / "parameters/nasa9-records.json"
CEA_CONDENSED = PACKETS / "nasa-cea-condensed-thermochemistry/1"
CEA_CONDENSED_RECORDS = CEA_CONDENSED / "parameters/nasa9-condensed-records.json"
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


@pytest.fixture(scope="module", params=[NASA_RECORDS, CEA_GAS_RECORDS], ids=["appendix-d-v1", "cea-2021-v2"])
def nasa(request: pytest.FixtureRequest) -> tuple[ThermochemistryPacket, Path]:
    return ThermochemistryPacket(request.param), request.param


@pytest.fixture(scope="module")
def cea() -> ThermochemistryPacket:
    return ThermochemistryPacket(CEA_GAS_RECORDS)


@pytest.fixture(scope="module")
def mea() -> ThermochemistryRecord:
    return ThermochemistryPacket(MEA_RECORDS).select(["monoethanolamine"])


def pure(record: ThermochemistryRecord) -> Pure:
    # A neutral PC-SAFT declaration suffices because ideal calorics are independent of the residual parameters.
    return Pure(parameters([(44.0, 1.0, 3.5, 150.0)]), thermochemistry=record)


def ideal_values(model: Pure, temperature: float, pressure: float = P0) -> tuple[float | None, float | None, float | None]:
    state = model.state(temperature, rho=pressure / (R * temperature))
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
def test_nasa_table_b1(nasa: tuple[ThermochemistryPacket, Path], evidence: Any, species: str) -> None:
    packet, path = nasa
    model = pure(packet.select([species]))
    name = GAS_NAMES[list(TABLE_B1).index(species)]
    if path == CEA_GAS_RECORDS and name in APPENDIX_D_LOWER_200_K:
        state = model.state(T0, rho=P0 / (R * T0))
        assert state.thermochemistry_status == ThermochemistryStatus.OutsideInterval
        assert state.ideal_enthalpy is None
        return
    cp, h, s = TABLE_B1[species]
    compare_calorics(evidence, "Table B1", ideal_values(model, T0), (cp, h * 1000, s), species, T0)


@pytest.mark.parametrize(("species", "temperature"), JOINS)
def test_nasa_interval_joins(nasa: tuple[ThermochemistryPacket, Path], evidence: Any, species: str, temperature: float) -> None:
    record = nasa[0].select([species])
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
    catalog = {s["species_id"]: s for s in json.loads(CEA_GAS_RECORDS.read_text())["species"]}
    actual = [(s["species_id"], s["nasa_name"]) for s in document["species"]]
    assert actual == list(zip(TABLE_B1, GAS_NAMES, strict=True))
    for species in document["species"]:
        name = next(lines).split()[0]
        assert species["nasa_name"] == name
        count = int(next(lines).split()[0])
        expected_v1, expected_v2 = [], []
        for index in range(count):
            lower, upper = map(float, re.findall(r"\d+\.\d{3}", next(lines))[:2])
            coefficients = re.findall(r"[-+]?\d\.\d+D[+-]\d{2}", next(lines) + next(lines))
            interval = {"lower_K": lower, "upper_K": upper,
                        "coefficients": [float(value.replace("D", "E")) for value in coefficients]}
            expected_v2.append(interval.copy())
            if index == 0 and name in APPENDIX_D_LOWER_200_K:
                interval.update(lower_K=200.0, cea_2021_distribution_lower_K=lower)
            expected_v1.append(interval)
        assert species["intervals"] == expected_v1, name
        current = catalog[species["species_id"]]
        assert current["nasa_name"] == name and current["intervals"] == expected_v2, name
        for field in ("formation_enthalpy_298_15_J_per_mol", "h298_15_minus_h0_J_per_mol"):
            assert current[field] == species[field], (name, field)
    assert next(lines, None) is None


def test_nasa_hda_records_are_carried_over() -> None:
    old = json.loads((PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json").read_text())
    actual = json.loads(NASA_RECORDS.read_text())
    assert actual["species"][:4] == old["species"]


def test_cea_interval_sides(cea: ThermochemistryPacket, evidence: Any) -> None:
    record = cea.select(["ethanol"])
    model = pure(record)
    left, right = record.component_intervals[0]
    assert (left.lower, left.upper, right.lower, right.upper) == (300.0, 1000.0, 1000.0, 6000.0)
    for t in (math.nextafter(300.0, -math.inf), math.nextafter(6000.0, math.inf)):
        assert model.state(t, rho=P0 / (R * t)).thermochemistry_status == ThermochemistryStatus.OutsideInterval
        assert ideal_values(model, t) == (None, None, None)
    for label, t, interval in (
        ("first", 300.0, left),
        ("left of join", math.nextafter(1000.0, -math.inf), left),
        ("join", 1000.0, right),
        ("right of join", math.nextafter(1000.0, math.inf), right),
        ("last", 6000.0, right),
    ):
        single = pure(ThermochemistryRecord(P0, [[IdealInterval(interval.lower, interval.upper, True, True,
                                                               interval.correlation)]]))
        for quantity, actual, expected in zip(("Cp", "H", "S"), ideal_values(model, t), ideal_values(single, t), strict=True):
            assert expected is not None
            same(evidence, f"ethanol/{label}/{quantity}", actual, expected, rtol=1e-10, atol=0.0, temperature_K=t)


def test_cea_source_pressure_and_gas_constant(cea: ThermochemistryPacket, evidence: Any) -> None:
    electron = cea.select(["e-"])
    assert electron.standard_pressure == P0
    model = pure(electron)
    cp, h, s = ideal_values(model, 400.0)
    # The source electron interval has only a3 = 5/2 in Cp/R.
    same(evidence, "CEA electron/Cp", cp, 2.5 * 8.314510, rtol=1e-10, atol=0.0)
    assert cp is not None and h is not None and s is not None
    for pressure in (101325.0, 2.0 * P0):
        cp_p, h_p, s_p = ideal_values(model, 400.0, pressure)
        assert (cp_p, h_p) == (cp, h)
        same(evidence, "CEA electron/S pressure", s_p, s - R * math.log(pressure / P0),
             rtol=1e-10, atol=0.0, ideal_pressure_Pa=pressure)


@pytest.mark.parametrize(("coefficient_index", "property_index"), [(7, 1), (8, 2)], ids=["b1-enthalpy", "b2-entropy"])
def test_cea_nasa9_integration_constants(
    cea: ThermochemistryPacket, tmp_path: Path, evidence: Any, coefficient_index: int, property_index: int,
) -> None:
    document = json.loads(CEA_GAS_RECORDS.read_text())
    methane = next(r for r in document["species"] if r["species_id"] == "methane")
    document["species"] = [methane]
    assert methane["formation_enthalpy_298_15_J_per_mol"] == -74600.0
    # Audit metadata never adds an offset. Only b1 and b2 change H and S respectively.
    methane["formation_enthalpy_298_15_J_per_mol"] += 50000
    methane["h298_15_minus_h0_J_per_mol"] += 12345
    methane["intervals"][0]["coefficients"][coefficient_index] += 100.0
    path = tmp_path / "methane.json"
    path.write_text(json.dumps(document))
    shifted = ideal_values(pure(ThermochemistryPacket(path).select(["methane"])), T0)
    baseline = ideal_values(pure(cea.select(["methane"])), T0)
    for index, (before, after) in enumerate(zip(baseline, shifted, strict=True)):
        assert before is not None and after is not None
        expected = before + 100.0 * 8.314510 if index == property_index else before
        same(evidence, f"methane/integration-constant/{index}", after, expected, rtol=1e-10, atol=0.0)


def test_cea_row_dispositions(cea: ThermochemistryPacket) -> None:
    with (CEA_GAS / "sources/row-disposition.csv").open(newline="") as gas_file, (
        CEA_CONDENSED / "sources/row-disposition.csv"
    ).open(newline="") as condensed_file:
        gas, condensed = list(csv.DictReader(gas_file)), list(csv.DictReader(condensed_file))
    rows = sorted(gas + condensed, key=lambda row: int(row["source_start_line"]))
    sections = Counter(row["source_section"] for row in rows)
    assert sections == {"products": 2030, "reactants-only": 81}
    # The 80 reactant-only display names include two distinct n-Butanol records.
    assert len({r["source_name"] for r in rows if r["source_section"] == "reactants-only"}) == 80
    assert sum(int(r["cp_interval_count"]) == 0 for r in rows) == 54
    assert (int(rows[0]["source_start_line"]), int(rows[-1]["source_end_line"])) == (65, 15801)
    for first, second in pairwise(rows):
        end_marker = first["source_section"] != second["source_section"]
        assert int(first["source_end_line"]) + 1 + end_marker == int(second["source_start_line"])
    assert tuple(r["packet_record_id"] for r in gas if r["disposition"] == "imported-ideal-gas") == cea.species_ids
    assert len(cea.species_ids) == 1269
    document = json.loads(CEA_CONDENSED_RECORDS.read_text())
    assert document["standard_pressure_Pa"] == 101325.0  # NASA/TP-2002-211556, printed p. 2.
    records = document["condensed_records"]
    assert len(records) == len({r["condensed_id"] for r in records}) == len(condensed) == 834
    assert [r["packet_record_id"] for r in condensed] == [r["condensed_id"] for r in records]
    assert {r["condensed_id"] for r in records if r["nasa_name"] == "Cr2O3(I)"} == {
        "Cr2O3(I)#2", "Cr2O3(I)#3", "Cr2O3(I)#4",
    }
    assert sum(r["disposition"] == "retained-condensed-invalid-bounds" for r in condensed) == 11
    diborane = next(r for r in records if r["condensed_id"] == "B2H6(L)#1")
    assert diborane["assigned_temperature_K"] == 180.590
    assert diborane["assigned_enthalpy_J_per_mol"] == 16445.0
    assert diborane["intervals"] == [] and "formation_enthalpy_298_15_J_per_mol" not in diborane


def test_cea_condensed_and_reactant_only_records_refuse_gas_admission(cea: ThermochemistryPacket) -> None:
    with pytest.raises(ParameterError, match="unsupported thermochemistry packet form or version"):
        ThermochemistryPacket(CEA_CONDENSED_RECORDS)
    for species in ("H2O(L)", "H2O(L)#2", "Cr2O3(I)#3", "B2H6(L)#1", "Air", "n-Butanol"):
        with pytest.raises(ParameterError, match="thermochemistry packet has no species"):
            cea.select([species])


def test_cea_binary_tp_and_ph(cea: ThermochemistryPacket, evidence: Any) -> None:
    species = ["benzene", "toluene"]
    residual = Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", species)],
                                       k_ij={("benzene", "toluene"): 0.0})
    model = Mixture(residual, thermochemistry=cea.select(species))
    pressure = 692155.2824229583
    feed = eq.Amounts(dict.fromkeys(species, 1.0))
    # Equimolar system totals are invariant to a caloric record swap. Pin each pure endmember's H as well.
    for name, x in zip(species, ([1.0, 0.0], [0.0, 1.0]), strict=True):
        reference = ideal_values(pure(cea.select([name])), 450.0)[1]
        assert reference is not None
        state = model.state(450.0, rho=P0 / (R * 450.0), x=x)
        same(evidence, f"benzene+toluene/{name}/ideal H", state.ideal_enthalpy, reference, rtol=1e-10, atol=0.0)
    tp = eq.solve_equilibrium(model, eq.Problem(T=450.0, P=pressure, feed=feed, phases=eq.Discover()))
    assert tp.success and tp.requested_tolerance_met and tp.declaration is not None, (tp.message, tp.classified_residuals)
    assert len(tp.amounts) == 2 and min(tp.amounts) > 0 and tp.molar_densities[0] > tp.molar_densities[1]
    compiled = eq.compile_problem(model, tp.declaration)
    h = tp.system_property(compiled, eq.SolvedStateObservableKind.SystemEnthalpy).value
    s = tp.system_property(compiled, eq.SolvedStateObservableKind.SystemEntropy).value
    # Check 11 source probe, at its published H and S precision.
    same(evidence, "benzene+toluene/TP/H", h, 133229.806, atol=0.0005, rtol=0.0)
    same(evidence, "benzene+toluene/TP/S", s, 587.37520, atol=0.000005, rtol=0.0)
    assert h is not None
    branches = ("liquid", "vapor")
    phases = [eq.Phase(spec.name, kind=branch, composition_guess=tp.phase_mole_fractions(i))
              for i, (spec, branch) in enumerate(zip(tp.declaration.phases, branches, strict=True))]
    ph = eq.solve_equilibrium(model, eq.Problem(T=eq.Free(449.0), P=pressure, feed=feed, phases=phases, enthalpy_j=h))
    assert ph.success and ph.requested_tolerance_met, (ph.message, ph.classified_residuals)
    same(evidence, "benzene+toluene/PH/T", ph.temperature, 450.0, rtol=1e-8, atol=0.0)
    for i, result in enumerate((tp, ph)):
        assert result.temperature is not None
        fractions = [result.phase_mole_fractions(j) for j in range(2)]
        for component, name in enumerate(species):
            amount = sum(n * x[component] for n, x in zip(result.amounts, fractions, strict=True))
            same(evidence, f"benzene+toluene/{i}/{name}/balance", amount, 1.0, rtol=1e-8, atol=0.0)
        states = [model.state(result.temperature, rho=rho, x=x)
                  for rho, x in zip(result.molar_densities, fractions, strict=True)]
        left, right = (state.log_fugacity_coefficient for state in states)
        assert left is not None and right is not None
        for component, (name, a, b) in enumerate(zip(species, left, right, strict=True)):
            assert a is not None and b is not None
            delta = math.log(fractions[0][component] / fractions[1][component]) + a - b
            same(evidence, f"benzene+toluene/{i}/{name}/ln fugacity closure", delta, 0.0, rtol=0.0, atol=1e-8)
    for j, (tp_n, ph_n) in enumerate(zip(tp.amounts, ph.amounts, strict=True)):
        same(evidence, f"benzene+toluene/PH/phase {j} amount", ph_n, tp_n, rtol=1e-8, atol=0.0)
        for k, (tp_x, ph_x) in enumerate(zip(tp.phase_mole_fractions(j), ph.phase_mole_fractions(j), strict=True)):
            same(evidence, f"benzene+toluene/PH/phase {j} x[{k}]", ph_x, tp_x, rtol=1e-8, atol=0.0)


@pytest.mark.parametrize(("temperature", "expected"), [
    (284.0, 81.69), (298.15, 84.54), (400.0, 103.63), (700.0, 146.91), (999.0, 174.70),
])
def test_zhang_table_3_cp(mea: ThermochemistryRecord, evidence: Any, temperature: float, expected: float) -> None:
    cp, *_ = ideal_values(pure(mea), temperature)
    evidence.compare("Zhang Table 3/Cp", cp, expected, temperature_K=temperature, criterion={"atol": 0.01, "rtol": 0.0})
    assert cp == pytest.approx(expected, abs=0.01, rel=0)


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
def test_zhang_table_3_open_bounds(mea: ThermochemistryRecord, temperature: float) -> None:
    state = pure(mea).state(temperature, rho=P0 / (R * temperature))
    assert state.thermochemistry_status == ThermochemistryStatus.OutsideInterval
    assert state.ideal_isobaric_heat_capacity is None


def test_formation_reference_survives_nasa_preparation_and_component_selection(tmp_path: Path, evidence: Any) -> None:
    from epcsaft import StatePoint, StatePointError

    document = json.loads(NASA_RECORDS.read_text())
    by_species = {entry["species_id"]: entry for entry in document["species"]}
    by_species["methane"]["formation_reference"] = {
        "enthalpy_basis": "Formation",
        "reference_state": "manufactured test anchor at 1 bar",
        "reference_temperature_K": T0,
        "enthalpy_offset_J_per_mol": -74600.0,
    }
    path = tmp_path / "tagged-nasa.json"
    path.write_text(json.dumps(document))
    record = ThermochemistryPacket(path).select(["ethane", "methane"])
    absent, methane = record.formation_references
    assert absent is None and methane is not None
    assert (methane.reference_state, methane.reference_temperature, methane.enthalpy_offset) == (
        "manufactured test anchor at 1 bar", T0, -74600.0,
    )
    model = Mixture(parameters([(30.0, 1.5, 3.5, 190.0), (16.0, 1.0, 3.7, 150.0)], [("k_ij", (0, 1), 0.0)]),
                    thermochemistry=record)
    point = StatePoint(model, temperature=T0, pressure=P0, phase="Vapor", fraction=(0.0, 1.0))
    same(evidence, "formation/packet/F-minus-NF", point.enthalpyF - point.enthalpyNF, -74600.0, 1e-12, 1e-10)
    assert point.enthalpyF == point.enthalpy
    with pytest.raises(StatePointError, match="entropy on Formation basis: untagged thermal curve"):
        _ = point.entropyF


# Neumann et al. (2022), Table 8, and RMG-Py 3.2.0 wilhoitTest.py.
MDEA = [8.314462618, 4., 31.94, 800., 29.98, 2382.]
ETHANE = [4*R, 21.5*R, 1068.68, .0977518, -16.3067, 26.2524, -12.6785]


def correlation_document() -> dict[str, Any]:
    def species(name: str, tag: str, coefficients: list[float], lo: float, hi: float, anchor: float) -> dict[str, Any]:
        return {"species_id": name, "intervals": [{
            "form": tag, "coefficients": coefficients.copy(), "lower_K": lo, "upper_K": hi,
            "lower_inclusive": True, "upper_inclusive": True, "reference_temperature_K": anchor,
            "reference_enthalpy_J_per_mol": 0., "reference_entropy_J_per_mol_K": 0.,
        }]}
    return {"schema": "ideal-gas-cp-correlation-records", "schema_version": 1, "standard_pressure_Pa": P0,
            "species": [species("MDEA", "planck-einstein", MDEA, 298., 650., T0),
                        species("ethane", "wilhoit-rmg", ETHANE, 300., 3000., 400.)]}


def load_correlations(tmp_path: Path, document: dict[str, Any]) -> ThermochemistryPacket:
    path = tmp_path / "curves.json"
    path.write_text(json.dumps(document))
    return ThermochemistryPacket(path)


@pytest.mark.parametrize("species,t,cp,h,s", [
    # Positive-exponential oscillator primitives and direct RMG get_enthalpy/get_entropy
    # increments evaluated in long double, without primitive offsets. SI molar units.
    ("MDEA", 300., 190.40387467679233, 351.13474563593345, 1.1740691045099214),
    ("MDEA", 450., 274.13601419283074, 35472.948870355806, 94.96872007181527),
    ("MDEA", 650., 358.00353792113283, 99173.77083936231, 211.14369082591746),
    ("ethane", 400., 7.803273337735782*R, 0., 0.),
    ("ethane", 1000., 14.601262197109849*R, 57702.74300963386, 84.12937363750692),
    ("ethane", 2000., 18.911751071541643*R, 200675.03082476697, 181.80994218529456),
])
def test_source_correlations(tmp_path: Path, evidence: Any, species: str, t: float, cp: float, h: float, s: float) -> None:
    model = pure(load_correlations(tmp_path, correlation_document()).select([species]))
    for label, actual, expected in zip(("Cp", "H", "S"), ideal_values(model, t), (cp, h, s), strict=True):
        same(evidence, f"{species}/{t}/{label}", actual, expected, atol=0., rtol=1e-10)


@pytest.mark.parametrize("index,field,bad", [
    (0, "coefficients", MDEA[:2]), (0, "coefficients", MDEA[:-1]), (0, "coefficients", [0., *MDEA[1:]]),
    (0, "coefficients", [True, *MDEA[1:]]), (0, "coefficients", [*MDEA[:-1], -1.]),
    (0, "coefficients", [*MDEA[:-1], math.inf]), (1, "coefficients", ETHANE + [1.]),
    (1, "coefficients", [*ETHANE[:2], 0., *ETHANE[3:]]), (1, "coefficients", [*ETHANE[:2], True, *ETHANE[3:]]),
    (1, "coefficients", [*ETHANE[:-1], math.nan]), (0, "reference_temperature_K", 0.),
    (0, "reference_temperature_K", True), (1, "reference_temperature_K", 299.),
    (1, "reference_entropy_J_per_mol_K", math.nan), (1, "reference_entropy_J_per_mol_K", False),
    (0, "reference_enthalpy_J_per_mol", math.inf), (0, "reference_enthalpy_J_per_mol", True),
    (0, "lower_K", True), (1, "upper_K", True),
    (1, "form", "wilhoit"), (0, "lower_inclusive", 1),
])
def test_correlation_admission(tmp_path: Path, index: int, field: str, bad: object) -> None:
    doc = correlation_document()
    doc["species"][index]["intervals"][0][field] = bad
    with pytest.raises(ParameterError):
        load_correlations(tmp_path, doc)


def test_correlation_packet_structure(tmp_path: Path) -> None:
    doc = correlation_document()
    with pytest.raises(ParameterError, match="form or version"):
        load_correlations(tmp_path, doc | {"schema_version": True})
    for pressure in (0., -1., math.inf, True):
        with pytest.raises(ParameterError, match="pressure"):
            load_correlations(tmp_path, doc | {"standard_pressure_Pa": pressure})
    mdea, ethane = doc["species"]
    with pytest.raises(ParameterError, match="duplicate"):
        load_correlations(tmp_path, doc | {"species": [mdea, mdea]})
    with pytest.raises(ParameterError, match="missing ideal intervals"):
        load_correlations(tmp_path, doc | {"species": [mdea | {"intervals": []}]})
    for row in (mdea, ethane):
        interval = row["intervals"][0]
        for key in interval:
            with pytest.raises(KeyError):
                load_correlations(tmp_path, doc | {"species": [row | {"intervals": [
                    {k: v for k, v in interval.items() if k != key}]}]})


def test_correlation_join_and_reselection(tmp_path: Path, evidence: Any) -> None:
    doc = correlation_document()
    left, right = (item["intervals"][0] for item in doc["species"])
    left.update(upper_K=400., upper_inclusive=False)
    right.update(lower_K=400., reference_enthalpy_J_per_mol=123.)
    doc["species"] = [{"species_id": "probe", "intervals": [right, left]}]
    model = pure(load_correlations(tmp_path, doc).select(["probe"]))
    for t in (350., 400., 500., 350.):
        action = model.density_actions(t, 10., observables=[PropertyObservable.IdealEnthalpy],
                                       directions=[DensityActionDirection(1.)]).results[0]
        if t == 400.:
            assert action.value == 123. and action.status == PropertyActionStatus.ThermalBoundary and action.action is None
        else:
            source = "MDEA" if t < 400. else "ethane"
            reference = pure(load_correlations(tmp_path, correlation_document()).select([source]))
            cp = ideal_values(reference, t)[0]
            assert cp is not None
            same(evidence, f"reselect/{t}", action.action, cp, atol=0., rtol=1e-10)
    for upper in (399., 401.):
        left.update(upper_K=upper)
        with pytest.raises(ParameterError, match="overlapping or gapped"):
            load_correlations(tmp_path, doc)
    left.update(upper_K=400., upper_inclusive=True)
    with pytest.raises(ParameterError, match="overlapping or gapped"):
        load_correlations(tmp_path, doc)
    right.update(lower_inclusive=False)
    with pytest.raises(ParameterError, match="anchor outside"):
        load_correlations(tmp_path, doc)


def test_correlation_permutation_and_coverage(tmp_path: Path, evidence: Any) -> None:
    packet = load_correlations(tmp_path, correlation_document())
    curves = packet.select(["ethane", "MDEA"]).component_intervals
    first, second = (group[0].correlation.form for group in curves)
    assert isinstance(first, IdealScaledPolynomial) and first.coefficients == ETHANE
    assert isinstance(second, IdealOscillatorSum) and second.coefficients == MDEA
    poly = IdealInterval(300., 800., True, True, IdealCorrelation(IdealPolynomial([35.], 400., 0., 0.), P0))
    curves.append([poly])

    def ideal_parameters(names: list[str]) -> Parameters:
        gas = _core.ParameterDocument()
        gas.component_ids = names
        gas.base_choice, gas.association_choice, gas.electrolyte_choice, gas.permittivity_choice = "ideal-gas", "none", "none", "none"
        masses = {"ethane": 30.07, "MDEA": 119.16, "probe": 40.}
        entries = []
        for i, name in enumerate(names):
            entry = _core.ParameterEntry()
            entry.identity, entry.field, entry.index = name, "molar_mass", [i]
            entry.magnitude, entry.unit = masses[name], "gram / mole"
            entries.append(entry)
        gas.entries = entries
        return Parameters(_core.build_parameters(gas), tuple(names), ())

    names = ["ethane", "MDEA", "probe"]
    params = ideal_parameters(names)
    x = [.2, .5, .3]
    model = Mixture(params, thermochemistry=ThermochemistryRecord(P0, curves))
    state = model.state(450., rho=10., x=x)
    cp, cv = state.total_isobaric_heat_capacity, state.total_isochoric_heat_capacity
    assert cp is not None and cv is not None
    same(evidence, "mixed/Cp-Cv", cp-cv, R, atol=0., rtol=1e-10)
    permuted = Mixture(ideal_parameters(names[::-1]), thermochemistry=ThermochemistryRecord(P0, curves[::-1]))
    other = permuted.state(450., rho=10., x=x[::-1])
    same(evidence, "mixed/permuted Cp", other.total_isobaric_heat_capacity, cp, atol=0., rtol=1e-10)
    missing = Mixture(params, thermochemistry=ThermochemistryRecord(P0, [*curves[:2], []]))
    absent = missing.state(450., rho=10., x=x)
    assert absent.thermochemistry_status == ThermochemistryStatus.MissingRecord and absent.total_enthalpy is None
    assert absent.residual_enthalpy == state.residual_enthalpy == 0.


@pytest.mark.parametrize("species", ["MDEA", "ethane"])
def test_correlation_pressure_and_actions(tmp_path: Path, species: str, evidence: Any) -> None:
    doc = correlation_document()
    record = load_correlations(tmp_path, doc).select([species])
    model = pure(record)
    t = 450.
    shifted = load_correlations(tmp_path, doc | {"standard_pressure_Pa": 2*P0}).select([species])
    # Hold the source fixed at 2 bar, request a 1 bar standard and then a 1 bar state.
    shifted.standard_pressure = P0
    cp, h, s = ideal_values(model, t)
    cp2, h2, s2 = ideal_values(pure(shifted), t)
    assert s is not None and s2 is not None and cp == cp2 and h == h2
    same(evidence, "entropy/source pressure", s2-s, -R*math.log(P0/(2*P0)), atol=0., rtol=1e-10)
    state = model.state(t, P=P0, phase="vapor")
    bare = Pure(model.parameters).state(t, rho=state.molar_density)
    assert state.residual_enthalpy == bare.residual_enthalpy and state.residual_entropy == bare.residual_entropy
    assert state.total_isobaric_heat_capacity is not None

    def actions(temperature: float, order: int) -> list[float]:
        results = model.pressure_actions(temperature, P0, phase="vapor",
            observables=[PropertyObservable.TotalEnthalpy, PropertyObservable.TotalEntropy],
            directions=[PressureActionDirection(1.)]*order).results
        rows = []
        for result in results:
            value = result.action if order else result.value
            assert result.status == PropertyActionStatus.Available and value is not None
            rows.append(value)
        return rows

    dh, ds = actions(t, 1)
    for name, value in (("dH", dh), ("TdS", t*ds)):
        same(evidence, name, value, state.total_isobaric_heat_capacity, atol=0., rtol=1e-10)
    for order in (1, 2, 3):
        slopes = [[(a-b)/(2*step) for a, b in zip(actions(t+step, order-1), actions(t-step, order-1), strict=True)]
                  for step in (2., 1., .5)]
        for i, exact in enumerate(actions(t, order)):
            a, b, c = (row[i] for row in slopes)
            coarse, fine = (4*b-a)/3, (4*c-b)/3
            evidence.observe(f"step-halving/{order}/{i}", centered=[a, b, c], richardson=[coarse, fine], exact=exact)
            assert abs(fine-coarse) < 1e-8*abs(fine)
            same(evidence, f"action/{order}/{i}", exact, fine, atol=0., rtol=1e-8)
    for target, h_goal, s_goal in (("PH", state.total_enthalpy, None), ("PS", None, state.total_entropy)):
        problem = eq.Problem(T=eq.Free(445.), P=P0, feed=eq.Amounts({"s0": 1.}), phases=[eq.Phase("V", kind="vapor")],
                             enthalpy_j=h_goal, entropy_j_per_k=s_goal)
        solved = eq.solve_equilibrium(model, problem)
        assert solved.success and solved.requested_tolerance_met, (solved.message, solved.classified_residuals)
        same(evidence, target, solved.temperature, t, atol=0., rtol=1e-10)
