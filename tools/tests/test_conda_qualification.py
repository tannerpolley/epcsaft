"""Conda qualification must bind the release archive, solver images, licenses and Python ABI."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "packaging/conda-forge"))
from package_evidence import ROOT, check_package, record
from qualification import platform_names
from render_recipe import RECIPE, render


def test_qualification_uses_the_candidate_and_keeps_recipe_tests(tmp_path):
    recipe = tmp_path / "recipe"
    shutil.copytree(RECIPE.parent, recipe)
    archive = tmp_path / "source.tar.gz"
    archive.write_bytes(b"candidate")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    revision = "a" * 40
    command = [sys.executable, recipe / "qualification/recipe.py", archive, revision, digest]
    subprocess.run(command, check=True)
    rendered = yaml.safe_load((recipe / "qualification-recipe.yaml").read_text())
    assert rendered["context"]["source_sha256"] == digest
    assert Path(rendered["source"][0]["path"]) == archive
    native, package = rendered["outputs"]
    assert native["build"]["script"]["env"]["EPCSAFT_QUALIFICATION"] == "1"
    assert package["build"]["script"]["env"]["EPCSAFT_SOURCE_REVISION"] == revision
    tests = package["tests"]
    assert all(test in tests for test in yaml.safe_load(RECIPE.read_text())["outputs"][1]["tests"])
    assert any(test.get("script") == ["python qualification/asl-load.py"] for test in tests)
    assert any(test.get("files", {}).get("source") == ["qualification-runtime/"] for test in tests)
    archive.write_bytes(b"changed")
    failed = subprocess.run(command, text=True, capture_output=True)
    assert failed.returncode and "archive SHA-256 mismatch" in failed.stderr


@pytest.mark.parametrize("solver", [None, "epcsaft_ipopt_31420.dll", "libipopt.3.dylib"])
def test_only_the_shared_lock_and_private_solver_are_loaded(tmp_path, monkeypatch, solver):
    monkeypatch.setattr(platform_names, "PACKAGE", tmp_path)
    monkeypatch.setattr(platform_names, "IPOPT", solver)
    images = [tmp_path / platform_names.LOCK]
    if solver:
        images.append(tmp_path / solver)
    platform_names.check_solver_images(images)
    with pytest.raises(AssertionError):
        platform_names.check_solver_images(images[1:])
    with pytest.raises(AssertionError):
        platform_names.check_solver_images([*images, tmp_path.parent / "libipopt.so"])


def test_package_bytes_and_inventory(tmp_path, monkeypatch):
    directory = tmp_path / "osx-arm64"
    directory.mkdir()
    recipe = yaml.safe_load(render(RECIPE.read_text(), release_sha256="c" * 64))
    version = recipe["context"]["version"]
    archive = directory / f"epcsaft-{version}-py313habc_0.conda"
    archive.write_bytes(b"python 3.13 package")
    info = tmp_path / "info"
    (info / "recipe").mkdir(parents=True)
    env = {"EPCSAFT_SOURCE_REVISION": f"v{version}", "EPCSAFT_SOURCE_SHA256": "c" * 64}
    (info / "recipe/rendered_recipe.yaml").write_text(yaml.safe_dump({"recipe": {"build": {"script": {"env": env}}}}))
    index = dict(name="epcsaft", version=version, subdir="osx-arm64", build="py313habc_0",
                 depends=["python_abi 3.13.* *_cp313"], license=recipe["about"]["license"])
    (info / "index.json").write_text(json.dumps(index))
    licenses = info / "licenses"
    for name in recipe["about"]["license_file"]:
        if name.endswith("/**"):
            continue
        dest = licenses / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes((ROOT / name).read_bytes() if name in ("LICENSE", "NOTICE") else b"terms")
    packets = json.loads((ROOT / "engine/data/bundled-packets.json").read_text())["packets"]
    for ref, packet in packets.items():
        for name in packet["notices"]:
            notice = licenses / "licenses/bundled-packets" / ref / name
            notice.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / "data/packets" / ref / name, notice)

    def extract(command, *, check):
        shutil.copytree(info, Path(command[-1]) / "info")

    monkeypatch.setattr(subprocess, "run", extract)
    record(directory, recipe, ["3.13"])
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert (directory / "SHA256SUMS").read_bytes() == f"{digest}  {archive.name}\n".encode()
    row, = json.loads((directory / "packages.json").read_text())
    assert row["sha256"] == digest and row["archive_sha256"] == "c" * 64
    assert row["licenses"]["LICENSE"] == hashlib.sha256((ROOT / "LICENSE").read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="expected Python"):
        record(directory, recipe, ["3.12", "3.13", "3.14"])
    with pytest.raises(ValueError, match="wrong package identity"):
        check_package(info, archive.name, "osx-64", recipe)
    for field, bad, reason in [
        ("depends", ["python_abi 3.14.* *_cp314"], "inconsistent Python ABI"),
        ("license", "MIT", "wrong license"),
    ]:
        (info / "index.json").write_text(json.dumps(index | {field: bad}))
        with pytest.raises(ValueError, match=reason):
            check_package(info, archive.name, directory.name, recipe)
    (info / "index.json").write_text(json.dumps(index))
    with pytest.raises(ValueError, match="source mismatch"):
        check_package(info, archive.name, directory.name, recipe | {"context": dict(version=version, source_sha256="f" * 64)})
    notice_text = (ROOT / "data/packets" / ref / name).read_text(encoding="utf-8")
    assert "\n" in notice_text
    notice.write_bytes(notice_text.replace("\n", "\r\n").encode("utf-8"))
    check_package(info, archive.name, directory.name, recipe)
    notice.write_bytes(b"altered")
    with pytest.raises(ValueError, match="altered packet notice"):
        check_package(info, archive.name, directory.name, recipe)


@pytest.mark.parametrize("platform", ["osx-arm64", "osx-64", "linux-64"])
def test_ipopt_link_flags_after_relocation(tmp_path, platform):
    script = (RECIPE.parent / "build-native.sh").read_text()
    rewrite = script.split("<<'PYTHON'\n", 1)[1].split("\nPYTHON", 1)[0]
    pc = tmp_path / "ipopt.pc"
    pc.write_text("prefix=/old\nLibs: -L${libdir} -lipopt\nLibs.private: -lmumps\n")
    subprocess.run([sys.executable, "-", pc, platform], input=rewrite, text=True, check=True)
    flags = "-L${libdir} -lipopt"
    if platform.startswith("osx-"):
        flags += " -llapack -lblas -Wl,-rpath,${libdir}"
    assert pc.read_text().splitlines() == ["prefix=${pcfiledir}/../..", f"Libs: {flags}", "Libs.private: -lmumps"]


def test_ipopt_import_library_links_openblas():
    script = (RECIPE.parent / "build-ipopt-win.sh").read_text()
    assert r"Libs: -L\${libdir} -lepcsaft_ipopt_31420 -lopenblas" in script.splitlines()
