"""Exercise both controllers with deterministic worker replies and real gate logic."""

import json
import runpy
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

TOOLS = Path(__file__).resolve().parents[1]
CORPUS = runpy.run_path(str(TOOLS / "check-equilibrium-corpora"))
TIMING = runpy.run_path(str(TOOLS / "time-key-solves"))
import engine_identity

EQUILIBRIA = [
    "case-6/figure-2-point-7/cold", "case-6/figure-2-point-7/accepted",
    "case-7/flash-5918.5286-Pa/cold", "case-7/flash-5918.5286-Pa/accepted",
    "khudaida/sequential-8", "mea-nominally-unloaded/353.15-K",
]
FROZEN = ["mea-f1/residual-jacobian", "mea-cp/hilliard-353.15-K-0.358"]
SECTIONS = ["declared", "continuation", "asl"]


def image(backend):
    rust = backend == "rust"
    return {
        "backend": backend, "prepared_stage": "prepared" if rust else "editable",
        "source_revision": "a" * 40, "extension": "/pkg/_core.so", "extension_sha256": "b" * 64,
        "asl_library": "/pkg/asl.so", "asl_library_sha256": "c" * 64,
        "native_library": "/pkg/_core.so" if rust else "/pkg/native.so",
        "native_library_sha256": ("b" if rust else "d") * 64,
        "source_archive_sha256": "e" * 64 if rust else None,
        "wheel_sha256": "f" * 64 if rust else None, "conda_package": [],
        "linear_solver": None if rust else "mumps", "meson_build_dir": None if rust else "/build",
        "build_configuration": None if rust else "/build/options",
        "build_configuration_sha256": None if rust else "1" * 64,
        "meson_configuration_sha256": None if rust else "2" * 64, "lock_sha256": None if rust else "3" * 64,
    }


@pytest.fixture
def controller(tmp_path, monkeypatch):
    monkeypatch.setattr(engine_identity, "_source_identity", lambda root: ("a" * 40, None))
    monkeypatch.setitem(TIMING["main"].__globals__, "LINUX", False)
    monkeypatch.setenv("EPCSAFT_CORPORA_RELAUNCHED", "1")
    out = tmp_path / "out"

    def invoke(tool, identity, *flags):
        monkeypatch.setattr(subprocess, "check_output", lambda *a, **kw: json.dumps(identity))
        monkeypatch.setattr(sys, "argv", ["tool", "--collect-only", "--out", str(out), *flags])
        return tool["main"]()

    return invoke, out


@pytest.mark.parametrize("tool", [CORPUS, TIMING], ids=["corpus", "timing"])
@pytest.mark.parametrize(("backend", "key", "value"), [
    ("cpp", "source_revision", None), ("cpp", "lock_sha256", None),
    ("cpp", "meson_configuration_sha256", None), ("cpp", "build_configuration_sha256", None),
    ("cpp", "native_library_sha256", None), ("cpp", "linear_solver", None),
    ("rust", "source_archive_sha256", None), ("rust", "wheel_sha256", None),
    ("rust", "extension_sha256", None), ("rust", "asl_library_sha256", None),
    ("rust", "native_library", "/pkg/native.so"), ("rust", "asl_library", "/other/asl.so"),
    ("rust", "meson_configuration_sha256", "1" * 64), ("rust", "prepared_stage", "editable"), ("rust", "meson_build_dir", "/build"),
])
def test_invalid_identity_exits_before_jobs(controller, tool, backend, key, value):
    invoke, _ = controller
    with pytest.raises(SystemExit) as error:
        invoke(tool, {**image(backend), key: value})
    assert error.value.code == 2


@pytest.mark.parametrize("backend", ["cpp", "rust"])
@pytest.mark.parametrize("partial", [False, True])
@pytest.mark.parametrize("fault", [None, "cross-load", "job"])
def test_corpus_collection(controller, monkeypatch, backend, partial, fault):
    invoke, out = controller
    identity = image(backend)
    jobs = []

    def run(command, **kwargs):
        name = Path(kwargs["stdout"].name).stem
        jobs.append(name)
        if "--section" in command:
            section = command[command.index("--section") + 1]
            directory = Path(command[-1])
            directory.mkdir(exist_ok=True)
            loaded = identity.copy()
            if fault == "cross-load" and section == "asl":
                loaded["extension"] = "/other/_core.so"
            (directory / f"{section}.json").write_text(json.dumps({"identity": loaded, "failure": None}))
        return SimpleNamespace(returncode=int(fault == "job" and name == "gross"))

    monkeypatch.setattr(subprocess, "run", run)
    assert invoke(CORPUS, identity, *(["--equilibrium-only"] if partial else [])) == bool(fault)
    manifest = json.loads((out / "scope.json").read_text())
    sections = SECTIONS if partial else ["declared", "continuation", "fitting", "asl"]
    assert manifest["expected_sections"] == sections
    assert manifest["scope"] == ("equilibrium-only" if partial else "complete")
    assert manifest["excluded_sections"] == (["fitting"] if partial else [])
    assert sorted(jobs) == sorted(["matrix-reference", "matrix", "cameretti", "gross", "neutral", "mea-family",
                                   *(f"replay-{s}" for s in sections)])
    assert set(json.loads((out / "accepted-inventories.json").read_text())["A"]["replay"]) == set(sections)
    if partial and not fault:
        monkeypatch.setattr(sys, "argv", ["tool", "--compare-only", str(out), str(out), "--out", str(out.parent / "full")])
        with pytest.raises(SystemExit):
            CORPUS["main"]()


def test_partial_comparator_retains_real_failures(tmp_path):
    for label in "AB":
        directory = tmp_path / label / "replay"
        directory.mkdir(parents=True)
        for section in SECTIONS:
            value = "False" if label == "B" and section == "continuation" else "True"
            (directory / f"{section}.csv").write_text(f"case,quantity,kind,value\nx,success,bool,{value}\n")
    failures = CORPUS["compare_replay"](tmp_path, SECTIONS)
    report = json.loads((tmp_path / "replay-compare.json").read_text())
    assert set(report) == set(SECTIONS)
    assert len(failures) == 1 and failures == report["continuation"]["failures"]


class Worker:
    closed = False

    def __init__(self, identity, fault):
        self.stdin = self.stdout = self
        self.identity, self.fault = identity, fault
        self.calls = []

    def write(self, line):
        self.calls.append(json.loads(line)["case"])

    def flush(self):
        pass

    def close(self):
        self.closed = True

    def wait(self, timeout):
        return 0

    def readline(self):
        case = self.calls[-1]
        if case == "__identity__":
            if self.fault == "stale" and len(self.calls) > 1:
                return json.dumps({**self.identity, "source_revision": "0" * 40})
            if self.fault == "cross-load":
                return json.dumps({**self.identity, "extension": "/other/_core.so"})
            return json.dumps(self.identity)
        if case == "starts":
            return "{}"
        row = {"point": case, "raw_rows": 1, "classified_rows": 1, "success": True, "criterion_met": True,
               "conditioning_warnings": int(self.fault == "warning" and case == EQUILIBRIA[0]),
               **dict.fromkeys(TIMING["count_keys"](case), 1),
               **{key: [1.0] for key in TIMING["quantities"](case)}}
        return json.dumps({"rows": [row], "seconds": 1, "cpu_seconds": 1, "reference_taylor_evaluations": 0})


@pytest.mark.parametrize("backend", ["cpp", "rust"])
@pytest.mark.parametrize("partial", [False, True])
@pytest.mark.parametrize("fault", [None, "warning", "cross-load", "stale"])
def test_timing_controller(controller, monkeypatch, backend, partial, fault):
    invoke, out = controller
    identity = image(backend)
    workers = []

    def launch(*args, **kwargs):
        workers.append(Worker(identity, fault))
        return workers[-1]

    monkeypatch.setattr(subprocess, "Popen", launch)
    flags = ["--equilibrium-only"] if partial else []
    if fault in ("cross-load", "stale"):
        with pytest.raises(RuntimeError, match="different Engine|image changed"):
            invoke(TIMING, identity, *flags)
        return
    assert invoke(TIMING, identity, *flags) == int(bool(fault))
    summary = json.loads((out / "summary.json").read_text())
    expected = EQUILIBRIA if partial else EQUILIBRIA + FROZEN
    assert summary["scope"] == ("equilibrium-only" if partial else "complete")
    assert summary["excluded_cases"] == (FROZEN if partial else [])
    assert summary["expected_cases"] == list(summary["cases"]) == expected
    assert summary["environments"]["A"]["backend"] == backend
    for worker in workers:
        assert set(worker.calls) - {"__identity__", "starts"} == set(expected)
    if partial and not fault:
        compare = ["tool", "--compare-only", str(out), str(out), "--out", str(out.parent / "partial"), "--equilibrium-only"]
        monkeypatch.setattr(sys, "argv", compare)
        assert TIMING["main"]() == 0
        monkeypatch.setattr(sys, "argv", ["tool", "--compare-only", str(out), str(out), "--out", str(out.parent / "full")])
        with pytest.raises(SystemExit):
            TIMING["main"]()


def test_fit_incompatible(controller, capsys):
    invoke, _ = controller
    with pytest.raises(SystemExit):
        invoke(TIMING, image("rust"), "--equilibrium-only", "--fit")
    assert "not allowed with argument" in capsys.readouterr().err


def test_cameretti_residual_is_diagnostic_but_each_band_must_close():
    residual = "declared_max_residual"
    assert residual in CORPUS["REPORTED"]
    for value, valid in [(1e-12, True), (2e-10, False), (float("nan"), False)]:
        row = {"declared_all_succeeded": True, residual: value, "declared_max_criterion": 1e-10}
        failures = CORPUS["unmet"]("band", [row], "declared_all_succeeded", residual,
                                   lambda r: r["declared_max_criterion"])
        assert bool(failures) != valid
