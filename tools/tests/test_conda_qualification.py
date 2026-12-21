"""Conda qualification must bind the release archive, Rust images, licenses and Python ABI."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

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
    revision = "a" * 40
    with tarfile.open(archive, "w:gz", pax_headers={"comment": revision}) as stream:
        stream.add(RECIPE, arcname="epcsaft/recipe.yaml")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    command = [sys.executable, recipe / "qualification/recipe.py", archive, revision, digest]
    subprocess.run(command, check=True)
    rendered = yaml.safe_load((recipe / "qualification-recipe.yaml").read_text())
    assert rendered["context"]["source_sha256"] == digest
    assert Path(rendered["source"][0]["path"]) == archive
    assert rendered["package"]["name"] == "epcsaft" and "outputs" not in rendered
    assert rendered["build"]["script"]["env"]["EPCSAFT_SOURCE_REVISION"] == revision
    tests = rendered["tests"]
    assert all(test in tests for test in yaml.safe_load(RECIPE.read_text())["tests"])
    assert any(test.get("script") == ["python qualification/asl-load.py"] for test in tests)
    assert any(test.get("files", {}).get("source") == ["qualification-runtime/"] for test in tests)
    archive.write_bytes(b"changed")
    failed = subprocess.run(command, text=True, capture_output=True)
    assert failed.returncode and "archive SHA-256 mismatch" in failed.stderr


def test_loaded_images_are_adjacent_and_exclusive(tmp_path, monkeypatch):
    package = tmp_path / "epcsaft"
    monkeypatch.setattr(platform_names, "PACKAGE", package)
    images = [package / platform_names.CORE, package / platform_names.ASL]
    platform_names.check_engine_images(images)
    for wrong in (images[:1], [*images, package / "libepcsaft_native.so"],
                  [*images, tmp_path / platform_names.CORE], [images[0], tmp_path / platform_names.ASL]):
        with pytest.raises(ValueError, match="image mismatch"):
            platform_names.check_engine_images(wrong)


def test_package_bytes_and_inventory(tmp_path, monkeypatch):
    directory = tmp_path / "osx-arm64"
    directory.mkdir()
    recipe = yaml.safe_load(render(RECIPE.read_text(), release_sha256="c" * 64))
    version = recipe["context"]["version"]
    archive = directory / f"epcsaft-{version}-py313habc_0.conda"
    archive.write_bytes(b"python 3.13 package")
    info = tmp_path / "extract/info"
    package = info.parent / "lib/python3.13/site-packages/epcsaft"
    package.mkdir(parents=True)
    core = package / "_core.cpython-313-darwin.so"
    asl = package / "libepcsaft_asl.dylib"
    core.write_bytes(b"core")
    asl.write_bytes(b"ASL")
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
        dest.write_bytes((ROOT / name).read_bytes())
    packets = json.loads((ROOT / "engine/data/bundled-packets.json").read_text())["packets"]
    for ref, packet in packets.items():
        for name in packet["notices"]:
            notice = licenses / "licenses/bundled-packets" / ref / name
            notice.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / "data/packets" / ref / name, notice)

    def extract(command, *, check):
        shutil.copytree(info.parent, Path(command[-1]), dirs_exist_ok=True)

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
    notice.write_text(notice_text, encoding="utf-8")
    hidden = package / "plugin.data"
    hidden.write_bytes(b"\x7fELF")
    with pytest.raises(ValueError, match="unexpected Rust native"):
        check_package(info, archive.name, directory.name, recipe)
    hidden.unlink()
    asl.unlink()
    with pytest.raises(ValueError, match="missing Engine native"):
        check_package(info, archive.name, directory.name, recipe)
