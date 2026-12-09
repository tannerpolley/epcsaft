"""Verify the Joback fallback's source math, fragmentation and native admission."""

import importlib
import json
import math
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R
from epcsaft import Pure, ThermochemistryPacket, ThermochemistryStatus
from tests.native_inputs import parameters
from tests.packets import PACKETS

TOOLS = PACKETS.parent / "tools"
T_REF = 298.15
P_REF = 100_000.0
TEMPERATURES = (T_REF, 500.0, 800.0)

# Independently evaluated from Thermo 0.6.0 Joback.Cpig using its source group counts.
# Values are printed to 9 decimal places in J/(mol K).
CASES = [
    ("ethanol", "CCO", {"1": 1, "2": 1, "20": 1}, (64.620912099, 94.221, 126.2298)),
    ("benzene", "c1ccccc1", {"14": 6}, (81.823615800, 140.045, 192.8396)),
    ("toluene", "Cc1ccccc1", {"1": 1, "14": 5, "15": 1}, (106.582970200, 172.73, 236.0792)),
    ("n-butane", "CCCC", {"1": 2, "2": 2}, (97.431080810, 147.272, 200.9288)),
    ("acetone", "CC(=O)C", {"1": 2, "24": 1}, (74.969755157, 109.6975, 146.85952)),
    ("cyclohexanone", "O=C1CCCCC1", {"11": 5, "25": 1}, (109.793144004, 188.745, 273.12)),
    ("p-dichlorobenzene", "Clc1ccc(Cl)cc1", {"14": 4, "15": 2, "17": 2}, (112.227770601, 161.07, 206.3172)),
]


@pytest.fixture
def joback(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    monkeypatch.syspath_prepend(str(TOOLS))
    return importlib.import_module("estimate_joback_cp")


@pytest.mark.parametrize(("species", "counts", "cp"), [(species, counts, cp) for species, _, counts, cp in CASES])
def test_group_counts_and_native_cp(joback: ModuleType, tmp_path: Path, species: str,
                                    counts: dict[str, int], cp: tuple[float, ...]) -> None:
    payload = joback.estimate_record(species, group_counts=counts)
    record = payload["species"][0]
    assert record["provenance"]["kind"] == "estimated"
    assert record["provenance"]["group_counts"] == counts
    path = tmp_path / "ideal-gas-cp-polynomial-records.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    thermo = ThermochemistryPacket(path).select([species])
    # Residual parameters play no part in the ideal-gas result.
    model = Pure(parameters([(44.0, 1.0, 3.5, 150.0)]), thermochemistry=thermo)
    for t, expected in zip(TEMPERATURES, cp, strict=True):
        actual = model.state(t, rho=P_REF / (R * t)).ideal_isobaric_heat_capacity
        assert actual == pytest.approx(expected, abs=5e-10, rel=0)
    if species == "p-dichlorobenzene":
        # Table IV used 1.874e-4 for Cl's c versus Table III's 1.87e-4.
        # Applying just this difference reproduces the Table V printed estimates.
        a, b, c, d = record["source_coefficients"]
        for t, printed in ((298.0, 112.3), (400.0, 139.2), (800.0, 206.8), (1000.0, 224.6)):
            corrected = a + b*t + (c + 2*(1.874e-4 - 1.87e-4))*t**2 + d*t**3
            assert round(corrected, 1) == printed


@pytest.mark.parametrize(("species", "smiles", "counts"), [(species, smiles, counts) for species, smiles, counts, _ in CASES])
def test_smiles_counts(joback: ModuleType, species: str, smiles: str, counts: dict[str, int]) -> None:
    pytest.importorskip("rdkit")
    manual = joback.estimate_record(species, group_counts=counts)["species"][0]
    automatic = joback.estimate_record(species, smiles=smiles)["species"][0]
    assert automatic["provenance"]["group_counts"] == counts
    assert automatic["coefficients"] == manual["coefficients"]


def test_smiles_dependency_is_optional(joback: ModuleType, monkeypatch: pytest.MonkeyPatch) -> None:
    def missing_rdkit(name: str) -> ModuleType:
        raise ModuleNotFoundError(name)

    monkeypatch.setattr(joback, "import_module", missing_rdkit)
    joback.estimate_record("acetone", group_counts={"1": 2, "24": 1})
    with pytest.raises(joback.JobackRefusal, match="requires RDKit"):
        joback.estimate_record("acetone", smiles="CC(=O)C")


@pytest.mark.parametrize("reference", [None, (-217_000.0, 290.0, "test fixture gas standard-state H and S")])
def test_native_anchors_integrals_and_bounds(joback: ModuleType, tmp_path: Path,
                                            reference: tuple[float, float, str] | None) -> None:
    payload = joback.estimate_record("acetone", group_counts={"1": 2, "24": 1}, reference=reference)
    record = payload["species"][0]
    assert record["provenance"]["reference_kind"] == ("sensible" if reference is None else "caller-supplied")
    path = tmp_path / "ideal-gas-cp-polynomial-records.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    thermo = ThermochemistryPacket(path).select(["acetone"])
    assert thermo.standard_pressure == P_REF
    model = Pure(parameters([(58.0, 1.0, 3.5, 150.0)]), thermochemistry=thermo)
    h_ref, s_ref = (0.0, 0.0) if reference is None else reference[:2]
    # Thermo 0.6.0 acetone worked example, in powers of absolute kelvin.
    a, b, c, d = 7.52, 0.26084, -0.0001207, 1.546e-8
    for t in TEMPERATURES:
        h = h_ref + a*(t-T_REF) + b*(t**2-T_REF**2)/2 + c*(t**3-T_REF**3)/3 + d*(t**4-T_REF**4)/4
        s = s_ref + a*math.log(t/T_REF) + b*(t-T_REF) + c*(t**2-T_REF**2)/2 + d*(t**3-T_REF**3)/3
        for p in (P_REF, 2*P_REF):
            state = model.state(t, rho=p / (R*t))
            # Double precision with allowance for cancellation in the uncentred integral.
            assert state.ideal_enthalpy == pytest.approx(h, rel=1e-12, abs=1e-10)
            assert state.ideal_entropy == pytest.approx(s - R*math.log(p/P_REF), rel=1e-12, abs=1e-10)
    for t in (297.0, 298.0, 1000.0, 1001.0):
        state = model.state(t, rho=P_REF / (R*t))
        assert state.thermochemistry_status == ThermochemistryStatus.OutsideInterval
        assert state.ideal_isobaric_heat_capacity is None

    t, step = 500.0, 0.01
    low, high = (model.state(x, rho=P_REF/(R*x)).ideal_enthalpy for x in (t-step, t+step))
    assert low is not None and high is not None
    # Centred difference error is Cp''(T)*step²/6, below 4e-9 J/(mol K) here.
    assert (high-low)/(2*step) == pytest.approx(109.6975, abs=1e-8, rel=0)


@pytest.mark.parametrize(("counts", "message"), [
    ({"99": 1}, "unknown Joback group"),
    ({"34": 1}, "no published Cp"),
    ({}, "nonempty"),
    ({"1": 0}, "positive integer"),
    ({"1": -1}, "positive integer"),
    ({"1": 1.5}, "positive integer"),
    ({"1": True}, "positive integer"),
    ({"1": "2"}, "positive integer"),
])
def test_refuses_invalid_counts(joback: ModuleType, counts: dict[str, object], message: str) -> None:
    with pytest.raises(joback.JobackRefusal, match=message):
        joback.estimate_record("invalid", group_counts=counts)


@pytest.mark.parametrize(("smiles", "message"), [
    ("CC[NH3+]", "charged atoms"),
    ("CCO.CCO", "disconnected fragments"),
    ("CCO\nCC", "internal whitespace"),
    ("CCN", "unsupported element"),
    ("CC([H])O", "explicit hydrogen atom"),
    ("C1COCC1", "carbocyclic"),
    ("c1ccc2ccccc2c1", "carbocyclic"),
    ("CC(=O)Cl", r"atom indices \[1, 2\]"),
    ("C1(->C)=CCCCC1", "unsupported bond type"),
])
def test_refuses_partial_or_unsupported_smiles(joback: ModuleType, smiles: str, message: str) -> None:
    pytest.importorskip("rdkit")
    with pytest.raises(joback.JobackRefusal, match=message):
        joback.estimate_record("invalid", smiles=smiles)


def test_aromatic_ring_ketone_tropone_matches_explicit_counts(joback: ModuleType) -> None:
    pytest.importorskip("rdkit")
    from_smiles = joback.estimate_record("tropone", smiles="O=C1C=CC=CC=C1")["species"][0]
    from_counts = joback.estimate_record("tropone", group_counts={"14": 6, "25": 1})["species"][0]
    assert from_smiles["provenance"]["group_counts"] == {"14": 6, "25": 1}
    assert from_smiles["coefficients"] == from_counts["coefficients"]


def test_cli_writes_local_record_and_refuses_replacement(tmp_path: Path) -> None:
    path = tmp_path / "ideal-gas-cp-polynomial-records.json"
    command = [sys.executable, str(TOOLS / "estimate_joback_cp.py"), "acetone", str(path),
               "--groups", '{"1":2,"24":1}']
    subprocess.run(command, check=True, capture_output=True, text=True)
    assert ThermochemistryPacket(path).species_ids == ("acetone",)
    original = path.read_bytes()
    repeat = subprocess.run(command, check=False, capture_output=True, text=True)
    assert repeat.returncode == 2
    assert "File exists" in repeat.stderr
    assert path.read_bytes() == original
