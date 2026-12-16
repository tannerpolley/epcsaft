"""Planted changes to the property timing gate and a real prepared-image control."""
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys

import pytest

TOOLS = Path(__file__).resolve().parents[1]
SCRIPT = TOOLS / "time-key-properties"


@pytest.fixture(scope="module")
def gate():
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(str(TOOLS))
        yield runpy.run_path(str(SCRIPT))


def test_frozen_inputs(gate):
    fixture = json.loads(gate["FIXTURE"].read_bytes())
    assert fixture["schema"] == 1 and fixture["repeats"] > 0
    assert set(fixture["cases"]) == {
        "neutral-liquid", "neutral-vapor", "dipolar", "quadrupolar", "associating", "electrolyte"
    }
    for name, case in fixture["cases"].items():
        document = json.loads(gate["packet"](case).read_bytes())
        assert set(case["components"]) <= {row["component_id"] for row in document["components"]}
        assert len(case["components"]) == len(case["x"])
        assert min(case["x"]) > 0 and math.fsum(case["x"]) == 1
        assert case["T_K"] > 0 and case["P_Pa"] > 0
        assert case["phase"] in {"vapor", "liquid"}
        if name == "electrolyte":
            assert case["reference"]["molality_mol_kg"] > 0 and case["x"][1] == case["x"][2]
        else:
            assert len(set(case["rho_mol_m3"])) == 2 and min(case["rho_mol_m3"]) > 0


def test_work_before_values(gate):
    compare = gate["compare"]
    a = {"work": {"roots": 1, "evaluations": 7}, "values": {"gamma": 0.5}}
    b = {"work": {"roots": 1, "evaluations": 8}, "values": {}}
    with pytest.raises(ValueError, match="evaluations"):
        compare(a, b, False)
    b["work"]["evaluations"] = 6
    with pytest.raises(ValueError, match="missing property"):
        compare(a, b, False)
    b["values"] = {"gamma": 0.5 + 4.9e-13}
    compare(a, b, False)
    with pytest.raises(ValueError, match="evaluations"):
        compare(a, b, True)
    for changed in (0.5 + 5.1e-13, math.inf, math.nan):
        b["values"]["gamma"] = changed
        with pytest.raises(ValueError, match="gamma"):
            compare(a, b, False)


def test_balanced_spread(gate):
    def result(*times):
        return gate["spread"]([{"A": {"wall": 100}, "B": {"wall": t}} for t in times], "wall")

    noisy = result(90, 100, 110, 110)
    assert noisy["zero_within_spread"]
    assert noisy["median_change_percent"] == pytest.approx(2.5)
    assert noisy["mad_percent"] == pytest.approx(7.5)
    assert not result(110, 110, 115, 115)["zero_within_spread"]
    with pytest.raises(ValueError, match="invalid wall"):
        result(0, 100)


def test_control_identity(gate):
    summary = dict(host="host", cpu=1, inputs={"packet": "sha"}, threads=1, images={"A": "old", "B": "new"})
    control = dict(summary, passed=True, same_image=True, images={"A": "old", "B": "old"})
    gate["check_control"](control, summary)
    for change in ({"host": "other"}, {"passed": False}, {"images": summary["images"]}, {"inputs": {}}):
        with pytest.raises(ValueError, match="control"):
            gate["check_control"]({**control, **change}, summary)
    identity = dict(prepared_stage="editable", source_revision="commit")
    for provenance in (("commit", False), ("other", True)):
        with pytest.raises(ValueError, match="editable"):
            gate["verify"](identity, provenance)


def test_live_control():
    root = TOOLS.parent
    python = root / ".venv" / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    probe = (
        "import epcsaft, sys; from importlib.metadata import version; "
        "version('epcsaft'); _, ev = epcsaft.provenance(); "
        "sys.exit(0 if ev is True or (isinstance(ev, str) and ev) else 2)"
    )
    if not python.is_file() or subprocess.run([python, "-c", probe], capture_output=True).returncode:
        pytest.skip("checkout has no clean prepared Engine")
    from tempfile import TemporaryDirectory

    (root / "build").mkdir(exist_ok=True)
    with TemporaryDirectory(dir=root / "build") as out:
        subprocess.run([python, SCRIPT, python, python, "--pairs", "1", "--out", out], check=True)
        summary = json.loads((Path(out) / "summary.json").read_bytes())
        assert summary["passed"] and summary["same_image"]
        assert summary["images"]["A"]["native_library_sha256"]
        assert summary["cases"]["electrolyte"]["replay"]["A"]["values"]["gamma_pm"] > 0
        for case in summary["cases"].values():
            assert case["replay"]["A"]["work"]["evaluations"] > 0
            assert [list(block) for block in case["blocks"]] == [["A", "B"], ["B", "A"]]


@pytest.mark.parametrize("field", ["molar_density", "residual_helmholtz",
                                  "residual_isobaric_heat_capacity", "residual_isochoric_heat_capacity"])
def test_liquid_nonpressure_stays_strict(gate, field):
    def replay(value):
        return {"work": {"roots": 1}, "values": {"root." + field: value}, "gas_constant": 8.3}

    with pytest.raises(ValueError, match=field):
        gate["compare"](replay(1.), replay(1. + 2e-12), False, {"phase": "liquid", "T_K": 300})


@pytest.mark.parametrize("row", ["root", "scalar", "batch0"])
def test_liquid_pressure_evidence(gate, row):
    def replay(pressure):
        return {"work": {"roots": 1}, "gas_constant": 8.3,
                "values": {row + ".molar_density": 20000., row + ".pressure": pressure}}

    case = {"phase": "liquid", "T_K": 300}
    compare = gate["compare"]
    a, b = replay(1e5), replay(1e5 + 5e-7)
    assert compare(a, a, False, case) == []
    evidence, = compare(a, b, False, case)
    assert evidence["property"] == row + ".pressure"
    assert evidence["ideal_Pa"] == pytest.approx(20000 * 8.3 * 300)
    assert 1e-7 < evidence["difference_Pa"] <= evidence["bound_Pa"]
    with pytest.raises(ValueError, match="pressure"):
        compare(a, replay(1e5 + 2e-6), False, case)
    with pytest.raises(ValueError, match="pressure"):
        compare(a, b, False, {**case, "phase": "vapor"})
    with pytest.raises(ValueError, match="pressure"):
        compare(a, b, True, case)
