"""Cross-host checks for Windows recipe selection, loader isolation and repaired names."""
import hashlib
import json
import os
import sys
from pathlib import Path
from zipfile import ZipFile

import pytest
import yaml
from test_wheel_inventory import INFO, VERSION, pe

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import wheel_windows as windows
from wheel_native import native_inventory
from wheel_windows_sources import IPOPT, builder, conda_source, package, provenance


def test_compiler_identity_uses_probe_versions_and_targets():
    # The Windows Flang 5 driver also identifies itself as clang.
    def probe(scratch):
        return "".join(
            f"clang version {version}\nTarget: x86_64-pc-windows-msvc\nThread model: posix\n"
            f"InstalledDir: {scratch}\\build_env\\Library\\bin\n"
            for version in ("21.1.2", "21.1.2", "5.0.0 ")
        )

    log = probe(r"D:\a\epcsaft\out\bld\rattler-build_epcsaft_1796688309")
    identity = windows.compiler_identity(log)
    assert identity.splitlines() == [
        "CC: clang version 21.1.2, Target: x86_64-pc-windows-msvc",
        "CXX: clang version 21.1.2, Target: x86_64-pc-windows-msvc",
        "F77: clang version 5.0.0, Target: x86_64-pc-windows-msvc",
    ]
    assert identity == windows.compiler_identity(probe(r"C:\Temp\other\bld\rattler-build_epcsaft_1797777777"))
    assert identity != windows.compiler_identity(log.replace("21.1.2", "21.1.3", 1))
    assert identity != windows.compiler_identity(log.replace("5.0.0", "5.0.1"))
    assert identity != windows.compiler_identity(log.replace("x86_64", "aarch64"))
    with pytest.raises(ValueError, match="compiler"):
        windows.compiler_identity(log.split("clang version 5")[0])


@pytest.mark.parametrize("python", ["3.12", "3.13", "3.14"])
def test_single_variant_and_pinned_source(tmp_path, python):
    archive = tmp_path / "archive with spaces.tar.gz"
    archive.write_bytes(b"candidate")
    template = windows.recipe(tmp_path / "recipe", archive, "a" * 40, python)
    directory = template.parent
    variant, = yaml.safe_load((directory / "variants.yaml").read_bytes())["python"]
    assert variant.split()[0] == python + ".*"
    recipe = yaml.safe_load(template.read_bytes())
    assert recipe["source"][0]["path"] == archive.as_posix()
    assert recipe["context"]["source_sha256"] == hashlib.sha256(b"candidate").hexdigest()
    assert recipe["outputs"][1]["inherit"] == recipe["outputs"][0]["staging"]["name"]
    native = windows.ROOT / "packaging/conda-forge/build-native.bat"
    assert (directory / "build-native.bat").read_bytes() == native.read_bytes()
    assert "ceres-solver " not in template.read_text()
    assert (directory / "build.bat").read_text().count("-Depcsaft_build=python") == 1


def test_no_builder_paths(monkeypatch, tmp_path):
    monkeypatch.setenv("SYSTEMROOT", str(tmp_path / "Windows"))
    for name in ("CONDA_PREFIX", "PATH", "PYTHONPATH", "PYTHONHOME", "LIBRARY_PREFIX", "VIRTUAL_ENV"):
        monkeypatch.setenv(name, "build-prefix")
    python = tmp_path / "venv/Scripts/python.exe"
    env = windows.clean_environment(python)
    assert env["PATH"].split(os.pathsep) == [str(python.parent), str(tmp_path / "Windows/System32")]
    assert "build-prefix" not in env.values()


def test_package_bytes_and_source_hash(tmp_path, monkeypatch):
    owner = tmp_path / "pkgs/libtest-1.0-build"
    directory = owner / "Library/bin"
    directory.mkdir(parents=True)
    dll = tmp_path / "test.dll"
    dll.write_bytes(b"staged DLL")
    (directory / dll.name).write_bytes(b"other build")
    with pytest.raises(ValueError, match="cached owner"):
        package(owner.parent, dll)
    (directory / dll.name).write_bytes(dll.read_bytes())
    assert package(owner.parent, dll) == owner
    info = owner / "info"
    (info / "recipe").mkdir(parents=True)
    (info / "licenses").mkdir()
    (info / "licenses/LICENSE").write_bytes(b"third party")
    (info / "index.json").write_text(json.dumps({"name": "libtest"}))
    (info / "recipe/meta.yaml").write_text("source:\n  url: https://example.org/source.zip\n  sha256: wrong\n")
    (tmp_path / "notices").mkdir()
    monkeypatch.setattr(builder, "download", lambda url, dest: dest.write_bytes(b"tampered"))
    with pytest.raises(ValueError, match="wrong source digest"):
        conda_source(owner, tmp_path, tmp_path)


def test_inventory_uses_repaired_member_and_original_source(tmp_path, monkeypatch):
    cache, notices, sources = (tmp_path / name for name in ("pkgs", "notices", "sources"))
    notices.mkdir()
    sources.mkdir()
    for package_name in ("eigen", "libboost-headers"):
        terms = cache / f"{package_name}-1/info/licenses"
        terms.mkdir(parents=True)
        (terms / "LICENSE").write_text(package_name)
    archive = "Ipopt-releases-3.14.20.tar.gz"
    url, digest = "https://example.org/ipopt", hashlib.sha256(b"source").hexdigest()
    monkeypatch.setattr(builder, "pins", lambda root: {archive: (url, digest)})
    monkeypatch.setattr(builder, "download", lambda url, dest: dest.write_bytes(b"source"))
    wheel = tmp_path / "repaired.whl"
    repaired = f"epcsaft.libs/epcsaft_ipopt_31420-{'a' * 32}.dll"
    with ZipFile(wheel, "w") as z:
        for filename in ("epcsaft_native.dll", "epcsaft_asl.dll", "epcsaft_ipopt_lock.dll", "_core.cp313-win_amd64.pyd"):
            z.writestr("epcsaft/" + filename, b"engine")
        z.writestr(repaired, b"ipopt")
    assert provenance(wheel, "cp313", tmp_path, cache, sources) == {
        repaired: {"origin": url, "license": "third-party/Ipopt", "source": archive, "source_sha256": digest}
    }


def test_real_delvewheel_keeps_lock_and_finds_asl_only_dependencies(tmp_path):
    tag = "cp313-cp313-win_amd64"
    raw = tmp_path / f"epcsaft-{VERSION}-{tag}.whl"
    lock = "epcsaft_ipopt_lock.dll"
    native = "epcsaft_native.dll"
    asl = "epcsaft_asl.dll"

    def lib(dll):
        return b"!<arch>\n" + dll.encode() + b"\0"

    with ZipFile(raw, "w") as z:
        z.writestr("epcsaft/__init__.py", b"")
        z.writestr("epcsaft/_core.cp313-win_amd64.pyd", pe(0x8664, [native, "msvcp140_1.dll", "msvcp140_2.dll"]))
        for dll, imports in [(native, [lock, IPOPT]), (asl, [lock, "extra.dll"]), (lock, [])]:
            z.writestr("epcsaft/" + dll, pe(0x8664, imports))
            z.writestr("epcsaft/" + dll[:-4] + ".lib", lib(dll))
        z.writestr(INFO + "/WHEEL", f"Wheel-Version: 1.0\nTag: {tag}\n")
        z.writestr(INFO + "/METADATA", f"Name: epcsaft\nVersion: {VERSION}\n")
        z.writestr(INFO + "/RECORD", b"")
    (tmp_path / IPOPT).write_bytes(pe(0x8664, ["openblas.dll"]))
    for name in ("openblas.dll", "extra.dll"):
        (tmp_path / name).write_bytes(pe(0x8664, []))
    implib = tmp_path / Path(IPOPT).with_suffix(".lib")
    implib.write_bytes(lib("ipopt.dll"))
    with pytest.raises(ValueError, match="wrong COFF"):
        windows.repair(tmp_path, tmp_path / "out", "cp313")
    implib.write_bytes(lib(IPOPT))
    with ZipFile(windows.repair(tmp_path, tmp_path / "out", "cp313")) as wheel:
        records = native_inventory(wheel, "win_amd64", "cp313")
        assert not any("msvcp140" in name.lower() for name in records)
        assert "epcsaft.libs/openblas.dll" in records
        assert any(name.startswith("epcsaft.libs/extra-") for name in records)
        assert lock in records["epcsaft/" + native]["needed"]
        assert lock in records["epcsaft/" + asl]["needed"]
