"""Exercise the common CLI on D1's loader fixtures, without compiling code."""
import hashlib
import json
import os
import platform
import subprocess
import sys
from zipfile import ZipFile

import pytest
from test_build_source_set import tarball
from test_wheel_inventory import COMMIT, INFO, ROOT, VERSION, candidate as candidate, collector
import wheel_linux
from wheel_compliance import verify_licenses
from wheel_staging import stage


@pytest.fixture
def repaired(candidate, monkeypatch):
    # Python 3.14 zipfile uses SOURCE_DATE_EPOCH for the input zip too.
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "946684800")

    def make(target="manylinux_2_28_x86_64"):
        with monkeypatch.context() as patch:
            # Stop the D1 fixture at repair, before its own collector call.
            patch.setattr(collector, "collect", lambda *args, **kwargs: None)
            return candidate(target)

    return make


@pytest.mark.parametrize("target", [
    "manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "macosx_11_0_arm64", "macosx_10_15_x86_64", "win_amd64",
])
def test_staging_cli(tmp_path, repaired, target):
    wheel = repaired(target)
    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    deps = tmp_path / "deps.json"
    licenses = tmp_path / "licenses"
    inputs = json.loads((tmp_path / "input.json").read_bytes())["members"]
    binary, = (name for name in inputs if "blas-" in name)
    dep = inputs[binary].copy()
    dep.pop("sha256")
    deps.write_text(json.dumps({binary: dep}), encoding="utf-8")
    subprocess.run([sys.executable, ROOT / "tools/wheel_staging.py", "--wheel", wheel, "--archive", archive,
                    "--commit", COMMIT, "--toolchain", "fixture", "--licenses-dir", licenses, "--dependencies", deps],
                   check=True)
    with ZipFile(wheel) as z:
        record, _ = verify_licenses(z)
        assert record["commit"] == COMMIT and record["toolchain"] == "fixture"
        assert record["members"][binary]["source"] == "blas.tar.gz"
        assert z.getinfo(f"{INFO}/epcsaft-native.json").date_time == (2000, 1, 1, 0, 0, 0)
        for path, row in record["members"].items():
            assert row["sha256"] == hashlib.sha256(z.read(path)).hexdigest()
            assert row["source_sha256"] == inputs[path]["source_sha256"]


def test_reject_stale_paths_and_supplied_hashes(tmp_path, repaired):
    wheel = repaired()
    deps = tmp_path / "deps.json"
    before = wheel.read_bytes()
    inputs = json.loads((tmp_path / "input.json").read_bytes())["members"]
    binary, = (name for name in inputs if "blas-" in name)
    for path, error in [("old/" + binary, "dependency paths"), (binary, "dependency fields")]:
        deps.write_text(json.dumps({path: inputs[binary]}), encoding="utf-8")
        with pytest.raises(ValueError, match=error):
            stage(wheel, tmp_path / f"epcsaft-{VERSION}.tar.gz", COMMIT, "fixture", tmp_path / "licenses", deps)
        assert wheel.read_bytes() == before

    archive = tmp_path / f"epcsaft-{VERSION}.tar.gz"
    tarball(archive, {f"epcsaft-{VERSION}/engine/VERSION.txt": VERSION.encode()})
    with pytest.raises(ValueError, match="commit"):
        stage(wheel, archive, COMMIT, "fixture", tmp_path / "licenses", deps)


@pytest.mark.parametrize("version, target, error", [
    ("3.11", "manylinux_2_28_x86_64", "Unsupported Python"),
    ("3.12", "manylinux_2_39_x86_64", "Unsupported platform"),
    ("3.13", "manylinux_2_28_" + ("aarch64" if platform.machine() == "x86_64" else "x86_64"), "Wrong runner"),
    ("3.14", f"manylinux_2_28_{platform.machine()}", "Wrong candidate commit"),
])
@pytest.mark.skipif(platform.machine() not in {"x86_64", "aarch64"} or sys.platform != "linux", reason="Linux runner")
def test_reject_invalid_build_inputs(tmp_path, version, target, error):
    result = subprocess.run(["bash", ROOT / "tools/wheel-linux.sh", version, target, "short", tmp_path / "candidate"],
                            capture_output=True, text=True)
    assert result.returncode == 2 and error in result.stderr


@pytest.mark.skipif(sys.platform != "linux", reason="Linux build script")
def test_no_host_manylinux_build(tmp_path):
    result = subprocess.run(["bash", ROOT / "tools/build-engine.sh", "--manylinux-wheel", tmp_path, "x", COMMIT, "image"],
                            env={**os.environ, "AUDITWHEEL_PLAT": ""}, capture_output=True, text=True)
    assert result.returncode == 2 and "pinned image" in result.stderr


@pytest.mark.parametrize("arch", ["x86_64", "aarch64"])
def test_match_auditwheel_inputs(tmp_path, monkeypatch, arch):
    # Simulate the container's RPM database and pre-patchelf library bytes.
    gcc = tmp_path / "gcc-8.src.rpm"
    gcc.write_bytes(b"gcc source")
    lapack = tmp_path / "lapack-3.12.0.tar.gz"
    lapack.write_bytes(b"netlib source")
    monkeypatch.setattr(wheel_linux.platform, "machine", lambda: arch)
    monkeypatch.setattr(wheel_linux.subprocess, "check_output",
                        lambda args, **kwargs: gcc.name if "--qf" in args else "gcc-runtime")
    monkeypatch.setattr(wheel_linux, "sha256", lambda path: hashlib.sha256(
        path.read_bytes() if path in (gcc, lapack) else path.name.encode()).hexdigest())
    libraries = ["libblas.so.3", "liblapack.so.3", "libgfortran.so.5"]
    if arch == "x86_64":
        libraries.append("libquadmath.so.0")
    grafts = [f"epcsaft.libs/{name.split('.')[0]}-{hashlib.sha256(name.encode()).hexdigest()[:8]}.so.{name[-1]}"
              for name in libraries]
    deps = wheel_linux.dependencies(grafts, tmp_path)
    assert set(deps) == set(grafts)
    for index, member in enumerate(grafts):
        expected = lapack if index < 2 else gcc
        assert deps[member]["source"] == expected.name
        assert deps[member]["source_sha256"] == hashlib.sha256(expected.read_bytes()).hexdigest()
    grafts[0] = "epcsaft.libs/libblas-aaaaaaaa.so.3"
    with pytest.raises(ValueError, match="libblas"):
        wheel_linux.dependencies(grafts, tmp_path)
