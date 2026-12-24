"""Offline qualification with real wheel metadata and a recorded uv invocation."""

import hashlib
import json
import subprocess
import sys
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
smoke = import_module("qualify_pse_smoke")


def wheel(folder, name, version, requires=()):
    stem = f"{name.replace('-', '_')}-{version}"
    path = folder / f"{stem}-py3-none-any.whl"
    with ZipFile(path, "w") as archive:
        archive.writestr(f"{stem}.dist-info/METADATA", f"Name: {name}\nVersion: {version}\n"
                         + "".join(f"Requires-Dist: {req}\n" for req in requires))
    return path


@pytest.fixture
def run(tmp_path, monkeypatch):
    calls = []
    installed = {"epcsaft": "0.3.0", "epcsaft-pse": "0.3.0", "idaes-pse": "2.13.0", "pyomo": "6.10.1"}

    def record(cmd, *, check):
        assert check
        calls.append(cmd)
        if cmd[2] == "check" and run.fail_check:
            raise subprocess.CalledProcessError(1, cmd)
        if cmd[-1].endswith(".whl"):
            assert Path(cmd[-1]).read_bytes() == wrapper.read_bytes()

    def versions(cmd):
        assert cmd[:2] == ["env/bin/python", "-c"]
        assert cmd[3:] == list(installed)
        return json.dumps(installed)

    monkeypatch.setattr(subprocess, "run", record)
    monkeypatch.setattr(subprocess, "check_output", versions)
    wrapper = wheel(tmp_path, "epcsaft-pse", "0.3.0", [
        "epcsaft<0.3,>=0.2.2", "idaes-pse>=2.13", "pyomo>=6.10.1", "watertap; extra == 'watertap'"])

    def run(version, digest=None):
        engine = wheel(tmp_path, "epcsaft", version)
        smoke.main(["--venv", "env", "--engine-wheel", str(engine), "--pse-wheel", str(wrapper),
                    "--pse-sha256", digest or hashlib.sha256(wrapper.read_bytes()).hexdigest()])
        return str(engine)

    run.calls = calls
    run.fail_check = False
    run.installed = installed
    return run


def test_strict(run):
    engine = run("0.2.2")
    create, install, check = run.calls
    assert create == ["uv", "venv", "--python", "3.13", "env"]
    assert install[:-1] == ["uv", "pip", "install", "--no-sources", "--python", "env/bin/python", engine, "pytest"]
    assert Path(install[-1]).name == "epcsaft_pse-0.3.0-py3-none-any.whl"
    assert check == ["uv", "pip", "check", "--python", "env/bin/python"]


def test_next_minor(run, capsys):
    engine = run("0.3.0")
    _, install, check, wrapper = run.calls
    assert install == ["uv", "pip", "install", "--no-sources", "--python", "env/bin/python",
                       engine + "[idaes]", "idaes-pse>=2.13", "pyomo>=6.10.1", "pytest"]
    assert check == ["uv", "pip", "check", "--python", "env/bin/python"]
    assert wrapper[:-1] == ["uv", "pip", "install", "--no-sources", "--no-deps", "--python", "env/bin/python"]
    assert Path(wrapper[-1]).name == "epcsaft_pse-0.3.0-py3-none-any.whl"
    assert "epcsaft >= 0.3 metadata compatibility" in capsys.readouterr().out


@pytest.mark.parametrize("version,digest,message", [
    ("0.2.1", None, "violates >=0.2.2"), ("0.3.0", "0" * 64, "SHA-256 mismatch"),
    ("bad", None, "unsupported version")])
def test_invalid_input(run, capsys, version, digest, message):
    with pytest.raises(SystemExit, match="2"):
        run(version, digest)
    assert message in capsys.readouterr().err
    assert not run.calls


@pytest.mark.parametrize("version", ["0.2.2", "0.3.0"])
def test_check_failure_stops_install(run, version):
    run.fail_check = True
    with pytest.raises(SystemExit, match="2"):
        run(version)
    assert run.calls[-1][2] == "check"


@pytest.mark.parametrize("name", ["epcsaft", "epcsaft-pse", "pyomo", "idaes-pse"])
def test_unexpected_installed_version(run, name, capsys):
    run.installed[name] = "0.1"
    with pytest.raises(SystemExit, match="2"):
        run("0.3.0")
    assert name in capsys.readouterr().err


def test_only_upper_caps_may_differ(tmp_path):
    for spec in ["pyomo", "epcsaft>=0.2.2,<0.3,!=0.3.0", "epcsaft==0.2.2", "epcsaft>0.3"]:
        path = wheel(tmp_path, "epcsaft-pse", "0.3.0", [spec])
        with pytest.raises(ValueError, match="missing epcsaft|violates"):
            smoke.requirements(smoke.metadata(path, "epcsaft-pse"), "0.3.0")
    assert list(smoke.bounds("~=1.2.3")) == [(">=", "1.2.3"), ("<", "1.3")]
    versions = ["1.dev1", "1a1", "1b1", "1rc1", "1", "1.post1.dev0", "1.post1"]
    assert sorted(reversed(versions), key=smoke.version) == versions


def test_workflow(tmp_path):
    config = yaml.safe_load((ROOT / ".github/workflows/qualification.yml").read_text())
    steps = config["jobs"]["linux-release"]["steps"]
    script, = (s["run"] for s in steps if s.get("name") == "Qualify the wheel with the PSE wrapper")
    assert "python3 tools/qualify_pse_smoke.py --venv build/pse-smoke" in script
    assert "--pse-url https://files.pythonhosted.org/" in script
    assert "--pse-sha256 4a71cc4868ad40de49810f12f53edcbb560e5be7bf8d409baa64b65892a39b7c" in script
    assert "import epcsaft_pse" in script and "test_release_compatibility.py::test_pse_wrapper_with_candidate_wheel" in script
    folder = tmp_path / "build/environment-wheel"
    folder.mkdir(parents=True)
    guard = script.split("python3 tools/")[0]
    for count in range(3):
        result = subprocess.run(["bash", "-ec", guard], cwd=tmp_path)
        assert (result.returncode == 0) == (count == 1)
        (folder / f"epcsaft-{count}.whl").touch()
