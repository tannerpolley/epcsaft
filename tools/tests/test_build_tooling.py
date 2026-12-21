"""Build scheduling, stage diagnostics and Rust setup."""
import os
import subprocess
import sys
from dataclasses import dataclass
from enum import Enum
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import pytest

TOOLS = Path(__file__).resolve().parents[1]

def run(args, **env):
    clean = {k: v for k, v in os.environ.items()
             if not k.startswith("EPCSAFT_") and k != "CI"}
    return subprocess.run([str(a) for a in args], env={**clean, **env}, capture_output=True, text=True, timeout=120, check=False)


def test_quiet_step_output():
    quiet = TOOLS / "quiet"
    noisy = ["bash", "-c", "echo one; echo two >&2; echo '12 passed'; exit ${1:-0}", "step"]
    passed = run([quiet, "pytest", *noisy])
    assert (passed.returncode, passed.stdout, passed.stderr) == (0, "", "pytest: 12 passed\n")
    silent = run([quiet, "", *noisy])
    assert (silent.returncode, silent.stdout, silent.stderr) == (0, "", "")
    failed = run([quiet, "pytest", *noisy, "7"])
    assert (failed.returncode, failed.stdout, failed.stderr) == (7, "", "one\ntwo\n12 passed\n")
    verbose = run([quiet, "pytest", *noisy], EPCSAFT_VERBOSE="1")
    assert (verbose.stdout, verbose.stderr) == ("one\n12 passed\n", "two\n")
    # A step ended by a timeout still shows what it had printed.
    ended = run(["timeout", "1", quiet, "hang", "bash", "-c", "echo started; sleep 5"])
    assert ended.returncode == 124 and "started" in ended.stderr



@pytest.mark.parametrize("cap", ["0", "auto", "-1"])
def test_build_cap(cap):
    bad = run([TOOLS / "build-jobs"], EPCSAFT_BUILD_JOBS=cap)
    assert bad.returncode == 2 and "positive integer" in bad.stderr
    assert run([TOOLS / "build-jobs"], EPCSAFT_BUILD_JOBS="1").stdout == "1\n"

def test_stub_checks_signature_fields_and_enums(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(TOOLS))
    checker = import_module("check-engine-architecture")
    monkeypatch.setattr(checker, "ROOT", tmp_path)
    stub = tmp_path / "engine/src/epcsaft/_core.pyi"
    stub.parent.mkdir(parents=True)
    stub.write_text("class Phase:\n    gas: Phase\nclass State:\n    density: float\ndef solve(pressure): ...\n")

    @dataclass
    class State:
        density: float

    core = SimpleNamespace(Phase=Enum("Phase", ["gas"]), State=State, solve=lambda pressure: None)
    monkeypatch.setitem(sys.modules, "epcsaft", SimpleNamespace(_core=core))
    assert checker.rule_stub_matches_extension() == []
    core.solve = lambda temperature: None
    core.Phase = Enum("Phase", ["gas", "liquid"])
    stub.write_text(stub.read_text().replace("density", "rho"))
    errors = checker.rule_stub_matches_extension()
    assert any("temperature" in e for e in errors)
    assert any("liquid" in e for e in errors)
    assert any("density" in e and "rho" in e for e in errors)
