"""Compare the installed Conda Engine against the wheel from the same sources."""

import json
import os
import platform
import subprocess
import sys
from pathlib import Path

runtime = Path("qualification-runtime").resolve()
source = runtime / "comparison-source"
evidence = Path(os.environ["EPCSAFT_QUALIFICATION_EVIDENCE"]).resolve()
out = evidence / "engine"
out.mkdir(parents=True, exist_ok=True)
os.environ.update(
    OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONUTF8="1", EPCSAFT_SOURCE_ROOT=str(source)
)
runner = dict(
    platform=platform.platform(),
    python=sys.version,
    source=json.loads((source / "source-identity.json").read_bytes()),
)
(out / "runner.json").write_text(json.dumps(runner, indent=2), encoding="utf-8")
failures = {}


def run(name, args, cwd=source):
    log = out / f"{name}.log"
    with log.open("w", encoding="utf-8") as stream:
        result = subprocess.run(
            args, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, check=False
        )
    if result.returncode:
        failures[name] = result.returncode
        print(log.read_text(encoding="utf-8", errors="replace"), flush=True)
    (out / "failures.json").write_text(json.dumps(failures, indent=2), encoding="utf-8")


run("installed-identity", [sys.executable, "tools/engine_identity.py"])
run(
    "asl-python",
    [sys.executable, runtime / "python-callers.py", runtime, out / "python-callers"],
)
run("pure-independent", [sys.executable, runtime / "pure-reference.py", out])
run(
    "installed-tests",
    [
        sys.executable,
        "-m",
        "pytest",
        "-vv",
        "--junitxml",
        out / "pytest.xml",
        "tests/test_release_compatibility.py::test_frozen_property_v5",
        "tests/test_release_compatibility.py::test_frozen_equilibrium_v9",
        "tests/regression/test_worker_processes.py",
        "tests/equilibrium/test_neutral_reference.py::test_source_reference_numerical_error",
        "tests/equilibrium/test_critical_envelope.py::test_saturation_conditioning_transport",
        "tests/eos/test_association_diagnostics.py",
    ],
    cwd=source / "engine",
)
for suite in ("installed", "surface", "equilibrium_surface", "regression_surface"):
    run(
        suite,
        [sys.executable, f"engine/rust/crates/epcsaft-py/tests/{suite}.py", "--verify"],
    )

# Use identical test dependencies and the same comparator tree on both sides.
(wheel,) = (evidence / "development-wheel").glob("epcsaft-*.whl")
dev = runtime / "development"
subprocess.run(
    [sys.executable, "-m", "venv", "--system-site-packages", dev], check=True
)
python = dev / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
subprocess.run(
    [
        python,
        "-m",
        "pip",
        "install",
        "--no-deps",
        "--no-index",
        "--ignore-installed",
        wheel,
    ],
    check=True,
)
corpora = "tools/check-equilibrium-corpora"
for label, interpreter in (("development", python), ("installed", sys.executable)):
    for suffix in ("", "-repeat"):
        name = label + suffix
        run(name, [interpreter, corpora, "--collect-only", "--out", out / name])
    run(
        label + "-AA",
        [
            sys.executable,
            corpora,
            "--compare-only",
            out / label,
            out / (label + "-repeat"),
            "--out",
            out / (label + "-AA"),
        ],
    )
run(
    "development-installed",
    [
        sys.executable,
        corpora,
        "--compare-only",
        out / "development",
        out / "installed",
        "--out",
        out / "development-installed",
    ],
)
if failures:
    raise SystemExit(f"Conda qualification failures: {failures}")
