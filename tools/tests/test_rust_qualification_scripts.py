"""Stage 4C planning and fail-closed evidence gates, without compiling the candidate."""

import hashlib
import json
import re
import runpy
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ROOT / "tools/qualify-rust"
COVERAGE = runpy.run_path(str(TOOLS / "coverage.py"))
REPLAY = runpy.run_path(str(TOOLS / "replay.py"))
MATRIX = runpy.run_path(str(TOOLS / "matrix.py"))


def cli(script: str, *args: object, success: bool = True) -> str:
    result = subprocess.run(
        [sys.executable, str(TOOLS / f"{script}.py"), *map(str, args)],
        capture_output=True,
        check=False,
        text=True,
    )
    assert (result.returncode == 0) == success, result.stderr
    return result.stdout if success else result.stdout + result.stderr


def write(path: Path, rows: object) -> Path:
    path.write_text(json.dumps(rows))
    return path


def test_manifest(tmp_path: Path) -> None:
    stage = tmp_path / "stage"
    cli("build", "--stage", stage, "--dry-run")
    pins = json.loads((stage / "manifest.json").read_bytes())
    assert (
        pins["revision"]
        == subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
    )
    assert pins["maturin"] == "1.16.0"
    assert pins["version"] == (ROOT / "engine/VERSION.txt").read_text().strip()
    assert (
        pins["lock_sha256"]
        == hashlib.sha256((ROOT / "engine/rust/Cargo.lock").read_bytes()).hexdigest()
    )
    assert "host: " + pins["target"] in pins["rustc"]
    assert pins["abi"] == sys.implementation.cache_tag.replace("cpython-", "cp")
    assert pins["profile"] == "release" and pins["features"] == []
    assert "outside checkout" in cli(
        "build", "--dry-run", "--stage", ROOT / "build", success=False
    )
    assert "forbidden migration" in cli(
        "build",
        "--dry-run",
        "--strict",
        "--feature",
        "live-oracle",
        "--stage",
        tmp_path / "bad",
        success=False,
    )


def test_pinned_build_tools(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(TOOLS))
    build = runpy.run_path(str(TOOLS / "build.py"))
    run = build["run"]
    pin_file = ROOT / "engine/rust/rust-toolchain.toml"
    channel = tomllib.loads(pin_file.read_text())["toolchain"]["channel"]
    calls = []
    installed = True
    target = tmp_path / "target"
    monkeypatch.setenv("CARGO_TARGET_DIR", str(target))
    monkeypatch.setattr(sys, "platform", "darwin")

    def capture(*cmd: str, cwd: Path = ROOT) -> str:
        if cmd[:2] == ("git", "status"):
            return ""
        if cmd[0] == "git":
            return run(*cmd, cwd=cwd)
        calls.append(cmd)
        if cmd == ("rustup", "run", channel, "rustc", "-vV"):
            if not installed:
                raise subprocess.CalledProcessError(1, cmd)
            return "rustc 1.96.1\nhost: x86_64-apple-darwin"
        if "cargo" in cmd and "tree" in cmd:
            return "epcsaft-py v0.0.0\nepcsaft-asl v0.0.0"
        if "rustc" in cmd and "cargo" in cmd:
            (target / "release").mkdir(parents=True)
            (target / "release/libepcsaft_asl.dylib").touch()
        if "uvx" in cmd:
            assert (cwd / "rust-toolchain.toml").read_bytes() == pin_file.read_bytes()
            raise RuntimeError("reached maturin")
        return ""

    monkeypatch.setitem(run.__globals__, "run", capture)
    runner = build["install_toolchain"]()
    assert calls == [("rustup", "run", channel, "rustc", "-vV")]
    calls.clear()
    installed = False
    runner = build["install_toolchain"]()
    assert calls == [
        ("rustup", "run", channel, "rustc", "-vV"),
        ("rustup", "toolchain", "install", channel, "--profile", "minimal", "--no-self-update"),
    ]
    calls.clear()
    installed = True
    pin = build["pins"](True, [], runner)
    assert calls[0] == ("rustup", "run", channel, "rustc", "-vV")
    assert calls[1][:5] == ("rustup", "run", channel, "cargo", "tree")
    calls.clear()
    with pytest.raises(RuntimeError, match="reached maturin"):
        build["wheel"](tmp_path, pin, "macosx_x86_64", runner)
    assert [cmd[:4] for cmd in calls] == [
        ("rustup", "run", channel, tool) for tool in ("cargo", "uvx")
    ]


def test_invalid_inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(TOOLS))
    pins = runpy.run_path(str(TOOLS / "build.py"))["pins"]
    rust = tmp_path / "engine/rust"
    rust.mkdir(parents=True)
    monkeypatch.setitem(pins.__globals__, "ROOT", tmp_path)
    monkeypatch.setitem(pins.__globals__, "RUST", rust)
    version = rust.parent / "VERSION.txt"
    version.write_text("latest")
    with pytest.raises(ValueError, match="VERSION"):
        pins(False, [])
    version.write_text("1.2.3")
    (rust / "Cargo.lock").write_text("version = 4")
    with pytest.raises(ValueError, match="Cargo.lock"):
        pins(False, [])


def test_actions_matrix(tmp_path: Path) -> None:
    jobs = json.loads(cli("matrix"))["include"]
    assert len(jobs) == 27
    for channel, targets in (
        (
            "wheel",
            "manylinux_2_28_x86_64 manylinux_2_28_aarch64 macosx_arm64 macosx_x86_64 win_amd64",
        ),
        ("conda", "linux-64 osx-arm64 osx-64 win-64"),
    ):
        assert {
            (j["platform"], j["python"]) for j in jobs if j["channel"] == channel
        } == {
            (target, py)
            for target in targets.split()
            for py in ("3.12", "3.13", "3.14")
        }
    workflow = (ROOT / ".github/workflows/rust-qualification.yml").read_text()
    assert (
        "workflow_dispatch:" in workflow
        and "matrix: ${{ fromJSON(needs.plan.outputs.matrix) }}" in workflow
    )
    assert "runs-on: ${{ matrix.host }}" in workflow
    assert "tools/verify-installed-wheel.py --wheel" in workflow
    assert {j["host"] for j in jobs} == {
        "ubuntu-24.04",
        "ubuntu-24.04-arm",
        "macos-15",
        "macos-15-intel",
        "windows-2022",
    }
    assert all(
        re.fullmatch(r"[^@]+@[a-f0-9]{40}", action)
        for action in re.findall(r"uses: (\S+)", workflow)
    )
    assert all(
        f"tools/qualify-rust/{script}.py" in workflow
        for script in ("build", "audit", "matrix", "coverage", "replay")
    )
    rows = [
        dict(
            job,
            tag=job["platform"].replace("macosx_", "macosx_14_0_"),
            sha256="a" * 64,
            manifest_sha256="b" * 64,
            lock_sha256="c" * 64,
            revision="d" * 40,
            status="pass",
        )
        for job in jobs
    ]
    assert not any(MATRIX["validate"](rows).values())
    for i, row in enumerate(rows[:-1]):
        directory = tmp_path / str(i)
        directory.mkdir()
        write(directory / "result.json", row)
    assert json.loads(cli("matrix", "--results", tmp_path, success=False))[
        "missing"
    ] == [rows[-1]["artifact"]]
    rows[0]["status"] = "failed"
    rows[1]["status"] = "unverified"
    rows[2]["abi"] = "cp311"
    rows[3]["sha256"] = "bad"
    report = MATRIX["validate"](rows + [rows[-1]])
    assert [len(report[k]) for k in ("failed", "unverified", "invalid")] == [1, 1, 3]


def inventory() -> list[dict[str, str]]:
    suites = {
        p.stem for p in (ROOT / "engine/tests/native").glob("regression*checks.cpp")
    }
    python = {p.stem for p in (ROOT / "engine/tests/regression").glob("test_*.py")}
    assert len(suites) == 16 and len(python) == 21
    return [
        {"platform": "linux-64", "suite": s, "id": "test_case[x]", "status": "pass"}
        for s in sorted(suites | python)
    ]


def test_freeze_and_retirements(tmp_path: Path) -> None:
    rows = inventory()
    retired = [
        dict(rows[0], suite=s, id=node)
        for s, node in (
            ("test_linear_solvers", "test_linear_solver[mumps]"),
            (
                "test_equilibrium_concurrency",
                "test_sparse_initialize_preserves_log_until_lock_acquired[trace]",
            ),
            (
                "test_asl_equilibrium_record",
                "test_sparse_asl_and_python_share_attempt_guard",
            ),
        )
    ]
    rows.extend(
        dict(rows[0], suite=s, id=node)
        for s, node in (
            ("test_mea_a7_vanished_liquid", "test_a7_seeded_optimizer_error"),
            (
                "test_problem",
                "test_ipopt_initialization_or_fatal_return_publishes_no_state",
            ),
            (
                "test_asl_equilibrium_record",
                "test_parameter_estimation_ipopt_round_trip",
            ),
        )
    )
    frozen = tmp_path / "freeze.json"
    cli("coverage", write(tmp_path / "a", rows + retired), "--freeze", frozen)
    report = json.loads(
        cli("coverage", frozen, "--candidate", write(tmp_path / "b", rows))
    )
    assert (
        len(report["retired"]) == 3
        and len(report["replaced"]) == 2
        and len(report["passed"]) == 40
    )
    for candidate in (
        rows[:-1],
        [dict(rows[0], status="skip"), *rows[1:]],
        [],
        rows + rows,
    ):
        cli(
            "coverage",
            frozen,
            "--candidate",
            write(tmp_path / "b", candidate),
            success=False,
        )
    with pytest.raises(ValueError, match="missing suites"):
        COVERAGE["freeze"](rows[1:])


def observation(**changes: Any) -> dict[str, Any]:
    return dict(
        {
            "host": "ubuntu-24.04",
            "suite": "actions",
            "artifact": "wheel",
            "key": "pressure",
            "value": 1.0,
            "unit": "Pa",
            "status": "pass",
            "cause": None,
            "order": "E4",
            "kind": "derivative",
            "estimate": 2e-10,
            "procedure": "wider",
            "evidence": "wide-run",
        },
        **changes,
    )


@pytest.mark.parametrize("order", ["E1", "E2", "E3", "E4", "E5"])
def test_rounding(order: str) -> None:
    compare = REPLAY["disposition"]
    a = observation(order=order)
    assert compare(a, dict(a, value=1 + 9e-13)) == "pass"
    b = dict(a, value=1 + 3e-10)
    assert compare(a, b) == ("bounded" if order in ("E4", "E5") else "fail")
    for changes in (
        {"unit": "bar"},
        {"status": "refusal"},
        {"cause": "limit"},
        {"estimate": -1},
        {"evidence": ""},
        {"value": 1 + 5e-10},
        {"value": float("nan")},
    ):
        assert compare(a, {**b, **changes}) == "fail"
    assert compare(dict(a, kind="fit"), dict(b, kind="fit")) == "fail"
    assert (
        compare(dict(a, value=0, exact=True), dict(a, value=-0.0, exact=True)) == "fail"
    )


def test_scale_and_replay(tmp_path: Path) -> None:
    a = observation(value=0, order="E1")
    b = dict(a, value=1e-14)
    compare = REPLAY["disposition"]
    assert compare(a, b) == "fail"
    assert (
        compare(
            dict(a, expected_zero=True, scale=1), dict(b, expected_zero=True, scale=1)
        )
        == "pass"
    )
    cpp = write(tmp_path / "a", [a, observation(key="absent")])
    rust = write(tmp_path / "b", [b])
    out = tmp_path / "report"
    cli("replay", cpp, rust, "--out", out, success=False)
    totals = json.loads((out / "summary.json").read_bytes())["totals"][0]
    assert totals["fail"] == totals["undecided"] == 1
    assert (out / "rust.json").read_bytes() == rust.read_bytes()
    cli("replay", rust, cpp, "--out", out, success=False)
    assert (out / "cpp.json").read_bytes() == cpp.read_bytes()
    cli("replay", cpp, cpp, "--out", tmp_path / "control")


def test_strict_lock_and_graph(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend(str(TOOLS))
    pins = runpy.run_path(str(TOOLS / "build.py"))["pins"]
    rust = tmp_path / "engine/rust"
    rust.mkdir(parents=True)
    (rust.parent / "VERSION.txt").write_text("1.2.3")
    monkeypatch.setitem(pins.__globals__, "ROOT", tmp_path)
    monkeypatch.setitem(pins.__globals__, "RUST", rust)
    lock = rust / "Cargo.lock"
    lock.write_text('version=4\n[[package]]\nname="dep"\nsource="registry+example"')
    dirty = True

    def run(*cmd: str, **kwargs: Path) -> str:
        if cmd[0] == "rustc":
            return "host: example"
        if cmd[0] == "git":
            return " M engine/rust/Cargo.lock" if dirty else ""
        assert cmd[cmd.index("--features") + 1] == "extension-module,extra"
        return "epcsaft-oracle v0.0.0"

    monkeypatch.setitem(pins.__globals__, "run", run)
    with pytest.raises(ValueError, match="dirty"):
        pins(True, [])
    dirty = False
    with pytest.raises(ValueError, match="unpinned"):
        pins(True, [])
    lock.write_text(lock.read_text() + '\nchecksum="' + "a" * 64 + '"')
    with pytest.raises(ValueError, match="oracle"):
        pins(True, ["extra"])


def test_evidence_must_match_job(tmp_path: Path) -> None:
    stage = tmp_path / "stage"
    stage.mkdir()
    job = next(j for j in MATRIX["MATRIX"] if j["platform"] == "linux-64")
    identity = dict(job, sha256="a" * 64, revision="b" * 40, lock_sha256="c" * 64)
    package = stage / "out/linux-64/test.conda"
    package.parent.mkdir(parents=True)
    package.write_bytes(b"candidate")
    manifest = write(stage / "manifest.json", job)
    identity.update(
        sha256=hashlib.sha256(package.read_bytes()).hexdigest(),
        manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
    )
    result = write(stage / "result.json", dict(identity, status="unverified"))
    rows = inventory()
    for name in ("candidate", "incumbent", "cpp", "rust"):
        raw = write(
            tmp_path / f"{name}.json",
            rows
            if name in ("candidate", "incumbent")
            else [observation(artifact=job["artifact"])],
        )
        identity[name] = hashlib.sha256(raw.read_bytes()).hexdigest()
    cli(
        "replay",
        tmp_path / "cpp.json",
        tmp_path / "rust.json",
        "--out",
        stage / "replay",
    )
    write(stage / "coverage.json", COVERAGE["compare"](rows, rows))
    write(tmp_path / "identity.json", dict(identity, sha256="d" * 64))
    args = ("--verify", stage, "--evidence", tmp_path)
    assert "wrong evidence sha256" in cli("matrix", *args, success=False)
    assert json.loads(result.read_bytes())["status"] == "unverified"
    write(tmp_path / "identity.json", identity)
    cli("matrix", *args)
    assert json.loads(result.read_bytes())["status"] == "pass"
