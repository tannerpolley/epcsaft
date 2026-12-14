"""#468. Pinned FeOs 0.10.3 references and grouped declaration falsifiers."""

from collections import Counter
from copy import deepcopy
import csv
from importlib import import_module
import json
import math
from pathlib import Path
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, ParameterError, Parameters, Pure, equilibrium as eq, regression
from tests.eos.test_gc_materializer import ROOT, require_feos_packet

CASES = Path(__file__).parents[1] / "cases/gc-pcsaft"
SOURCE = json.loads((CASES / "manifest.json").read_text())
TABLE = SOURCE["packet"].split("/")[0]
T = SOURCE["temperature_K"]


def read(name: str) -> list[dict[str, str]]:
    with (CASES / name).open() as stream:
        return list(csv.DictReader(stream))


def molecule(name: str) -> dict[str, Any]:
    groups, edges = SOURCE["declarations"][name]
    counts = Counter(groups)
    bonds = Counter(tuple(sorted((groups[i], groups[j]), key=list(counts).index)) for i, j in edges)
    return dict(group_counts=dict(counts), bonds=[[a, b, n] for (a, b), n in bonds.items()], phi=1)


@pytest.fixture
def estimate(monkeypatch: pytest.MonkeyPatch) -> Any:
    require_feos_packet(TABLE)
    monkeypatch.syspath_prepend(str(ROOT))
    resolve = import_module("data.tools.estimate_gc_pcsaft").estimate_parameters

    def document(names: str, **extra: Any) -> dict[str, Any]:
        specs = {k: molecule(k) for k in names.split("|") if k} | extra
        result = resolve(TABLE, "rehner2023", specs)
        assert result["materialization"][0]["packet_fingerprint"] == SOURCE["packet_fingerprint"]
        return dict(result)

    return document


def model(document: dict[str, Any]) -> Mixture | Pure:
    p = Parameters.from_mapping(document)
    return Pure(p) if len(p.component_ids) == 1 else Mixture(p)


def close(a: float, b: float, relative: float = 1e-6) -> bool:
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= relative * max(abs(a), abs(b))


@pytest.mark.parametrize(("reference", "control"), list(zip(read("bulk.csv"), read("coefficient-control.csv"), strict=True)))
def test_bulk(estimate: Any, reference: dict[str, str], control: dict[str, str], evidence: Any) -> None:
    names, kind = reference["components"], reference["state"]
    assert (names, kind) == (control["components"], control["state"])
    doc = estimate(names)
    x1 = float(reference["x1"])
    x = [x1] if x1 == 1 else [x1, 1 - x1]
    rho = float(reference["rho"])
    s = model(doc).state(T, rho=rho, x=x)
    doc["groups"]["bonds"] = []
    hs = model(doc).state(T, rho=rho, x=x).hard_chain
    actual = dict(hs=hs * R * T, bond=(s.hard_chain - hs) * R * T, hard_chain=s.hard_chain * R * T,
                  dispersion=s.dispersion * R * T, dipole=s.dipolar * R * T, association=s.association * R * T,
                  Z=s.compressibility_factor)
    assert s.log_fugacity_coefficient is not None
    for i, value in enumerate(s.log_fugacity_coefficient, 1):
        assert value is not None
        actual[f"ln_phi_{i}"] = value
    target = {k: float(reference[k]) for k in actual if k != "hard_chain"}
    target["hard_chain"] = target["hs"] + target["bond"]
    misses = [k for k in actual if not close(actual[k], target[k])]
    evidence.observe(f"gc/{names}/{kind}", actual=actual, feos=target, missed=misses)
    expected = SOURCE["coefficient_control"]["failed_raw_1e_6"].get(names, []) if kind == "liquid" else []
    # Keep the raw gate separate. Check every discrepancy against the same-state
    # coefficient-only experiment before reporting its failed raw comparison.
    for key in expected:
        assert close(actual[key], float(control["engine_" + key]), 1e-10)
        assert close(float(control["long_" + key]), target[key])
        assert close(float(control["matched_" + key]), target[key], 1e-9)
    assert misses == expected
    if misses:
        pytest.xfail(
            "Diagnosed source-constant precision difference (#468 A6 disposition: FeOs extended "
            f"universal coefficients + Debye factor; raw 1e-6 misses {misses}, controlled match < 1e-9)"
        )


def test_gc_reference_scripts_retained_and_verified() -> None:
    repo = Path(__file__).parents[3]
    for path_key, hash_key, container in (
        ("generator_script", "generator_sha256", SOURCE),
        ("control_script", "control_script_sha256", SOURCE["coefficient_control"]),
        ("probe_source", "probe_source_sha256", SOURCE["coefficient_control"]),
    ):
        script = repo / container[path_key]
        assert script.is_file(), f"missing retained qualification script {script}"
        import hashlib

        assert hashlib.sha256(script.read_bytes()).hexdigest() == container[hash_key]
    assert "Lead scientific disposition" in SOURCE["coefficient_control"]["disposition"]


@pytest.mark.parametrize("row", read("bubbles.csv"))
def test_bubble(estimate: Any, row: dict[str, str], evidence: Any) -> None:
    m = model(estimate(row["components"]))
    x = float(row["x1"])
    feed = eq.MoleFractions(dict(zip(m.component_ids, (x, 1 - x), strict=True)))
    result = eq.solve_equilibrium(m, eq.bubble_point(T=T, liquid=eq.Phase("L", kind="liquid"), feed=feed))
    assert result.success and result.requested_tolerance_met, result.message
    assert max(map(abs, result.residuals)) <= 1e-10
    assert result.molar_densities[0] > result.molar_densities[1] > 0
    assert result.mole_fractions[:2] == pytest.approx([x, 1 - x], abs=1e-10, rel=0)
    assert result.pressure is not None
    outputs = [result.pressure, *result.mole_fractions[2:]]
    expected = [float(row[k]) for k in ("P", "y1", "y2")]
    evidence.observe(f"bubble/{row['components']}/{x}", pressure_and_y=outputs, feos=expected)
    assert all(close(a, b) for a, b in zip(outputs, expected, strict=True))


def test_signed_carbon_and_nonpositive_thermal_volume(estimate: Any) -> None:
    doc = estimate("", neopentane=dict(group_counts={"CH3": 4, ">C<": 1}, bonds=[["CH3", ">C<", 4]], phi=1))
    assert doc["groups"]["rows"][1]["m"] == -.70131
    m = Pure(Parameters.from_mapping(doc))
    vapor = m.state(T, P=1e5, phase="vapor")
    replay = m.state(T, rho=vapor.molar_density, derived_properties=True)
    assert close(replay.pressure, 1e5, 1e-10) and replay.pressure_density_derivative > 0
    for row, (count, size, energy) in zip(doc["groups"]["rows"], [(2, 1., 100.), (-1, 1.24, 190.)], strict=True):
        row.update(m=count, sigma_angstrom=size, epsilon_over_k=energy)
    invalid = Pure(Parameters.from_mapping(doc))
    with pytest.raises(ValueError, match="grouped packing"):
        invalid.state(T, rho=100.)


def test_group_pairs_and_derived_coordinates(estimate: Any) -> None:
    doc = estimate("acetone|hexane")
    groups = doc["groups"]
    assert len(groups["pairs"]) == 4
    for nonzero in (True, False):
        index = next(i for i, row in enumerate(groups["pairs"]) if bool(row["k_ij"]) == nonzero)
        altered = deepcopy(doc)
        removed = altered["groups"]["pairs"].pop(index)
        assert removed["provenance"]["locator"]
        with pytest.raises(ValueError, match="missing unlike group pair"):
            Parameters.from_mapping(altered)
    unsourced = deepcopy(doc)
    next(pair for pair in unsourced["groups"]["pairs"] if pair["k_ij"] == 0)["provenance"].pop("locator")
    with pytest.raises(ParameterError, match="group pair provenance"):
        Parameters.from_mapping(unsourced)
    p = Parameters.from_mapping(doc)
    for family in ("group_m", "group_sigma", "group_k", "group_phi", "segment_count", "segment_diameter",
                   "dipole_moment", "dispersion_energy_over_k", "k_ij", "l_ij", "sigma_term_amplitude"):
        with pytest.raises(ParameterError, match="#475"):
            regression.active_parameter(p, family, "row-0")
        with pytest.raises(ParameterError, match="#475"):
            regression.coordinate(p, [(family, "row-0", 1.)], origin=1., scale=1.)
    with pytest.raises(ParameterError, match="complete component selection"):
        Parameters.from_mapping(doc, components=["hexane"])


@pytest.mark.parametrize("fault", ["same-owner", "l", "duplicate", "negative", "reversed", "cross", "sigma(T)",
                                   "charge", "quadrupole", "repeat", "site", "conflict"])
def test_refusals(estimate: Any, fault: str) -> None:
    doc = estimate("acetone|hexane")
    g = doc["groups"]
    if fault == "same-owner":
        g["pairs"].append(dict(g["pairs"][0], row_a="row-0", row_b="row-1", k_ij=0., l_ij=0.))
    elif fault == "l":
        g["pairs"][0]["l_ij"] = 1
    elif fault == "duplicate":
        g["bonds"].append(g["bonds"][0])
    elif fault == "negative":
        g["bonds"][0]["count"] = -1
    elif fault == "reversed":
        g["bonds"][0].update(row_a="row-1", row_b="row-0")
    elif fault == "cross":
        g["bonds"][0]["row_b"] = "row-3"
    elif fault == "sigma(T)":
        g["rows"][0]["sigma_terms"] = [1.]
    elif fault == "charge":
        doc["components"][1]["fixed"]["charge_number"]["value"]["magnitude"] = 1
    elif fault == "quadrupole":
        next(f for f in doc["model_families"] if f["kind"] == "polar")["choice"] = "quadrupole-quadrupole"
    elif fault == "repeat":
        g["rows"][1]["occurrences"] = 2
    elif fault == "site":
        g["site_rows"][0]["row_id"] = "row-2"
    elif fault == "conflict":
        doc["components"][0]["coefficients"].append(dict(identity="m", family="segment_count",
                                                         value=dict(magnitude=1., unit="dimensionless")))
    with pytest.raises(ValueError, match="group|unconsumed|missing"):
        Parameters.from_mapping(doc)


def test_cross_only_k_and_symmetric_phi(estimate: Any) -> None:
    ethanol = dict(group_counts={"CH3": 1, "CH2": 1, "OH": 1}, bonds=[["CH3", "CH2", 1], ["CH2", "OH", 1]], phi=1)
    doc = estimate("1-propanol", ethanol=ethanol)
    pure = model(estimate("1-propanol")).state(T, rho=800., x=[1.])
    energies = []
    for k in (0., -.0087):
        for pair in doc["groups"]["pairs"]:
            if (pair["row_a"], pair["row_b"]) in {("row-0", "row-5"), ("row-2", "row-3")}:
                pair["k_ij"] = k
        m = model(doc)
        endpoint = m.state(T, rho=800., x=[1., 0.])
        for field in ("hard_chain", "dispersion", "association", "dipolar", "pressure"):
            assert close(getattr(endpoint, field), getattr(pure, field), 1e-13)
        assert endpoint.log_fugacity_coefficient and pure.log_fugacity_coefficient
        a, b = endpoint.log_fugacity_coefficient[0], pure.log_fugacity_coefficient[0]
        assert a is not None and b is not None and close(a, b, 1e-13)
        energies.append(m.state(T, rho=800., x=[.5, .5]).dispersion)
    assert energies[0] != energies[1]
    for name in ("1-propanol", "acetone"):
        doc = estimate(name)
        before = model(doc).state(T, rho=1000., x=[1.])
        doc["groups"]["phi"][name] = 1.25
        after = model(doc).state(T, rho=1000., x=[1.])
        for field in ("hard_chain", "association", "dipolar"):
            assert getattr(before, field).hex() == getattr(after, field).hex()
        assert before.dispersion != after.dispersion


def test_straddling_dipole_convention(evidence: Any) -> None:
    """A28 is a convention difference. The independent mixed-cap sum is checked by native P4."""
    reference, = read("cap.csv")
    components = []
    rows = []
    for row in SOURCE["cap_rows"]:
        name = row["identifier"]
        fixed = dict(molar_mass=dict(value=dict(magnitude=row["molarweight"], unit="gram / mole")),
                     charge_number=dict(value=dict(magnitude=0., unit="elementary-charge")))
        components.append(dict(component_id=name, fixed=fixed))
        rows.append(dict(row_id=name, component_id=name, m=row["m"], sigma_angstrom=row["sigma"],
                         epsilon_over_k=row["epsilon_k"], dipole_debye=row["mu"]))
    choices = dict(base="pc-saft", association="none", electrolyte="none", permittivity="none", polar="dipole-dipole")
    pair = dict(row_a="short", row_b="long", k_ij=0., l_ij=0.,
                provenance=dict(source_id="A28", locator="synthetic zero unlike corrections"))
    doc = dict(schema="epcsaft.parameters", schema_version=1, components=components,
               model_families=[dict(kind=k, choice=v) for k, v in choices.items()],
               groups=dict(rows=rows, bonds=[], pairs=[pair]))
    x = float(reference["x1"])
    s = model(doc).state(T, rho=float(reference["rho"]), x=[x, 1 - x])
    assert s.log_fugacity_coefficient and all(v is not None for v in s.log_fugacity_coefficient)
    values = [s.dipolar * R * T, s.compressibility_factor, *s.log_fugacity_coefficient]
    feos = [float(reference[k]) for k in ("dipole", "Z", "ln_phi_1", "ln_phi_2")]
    evidence.observe("gc/straddling-cap", engine=values, feos=feos)
    for v, target in zip(values, feos, strict=True):
        assert v is not None and math.isfinite(v) and not close(v, target)
