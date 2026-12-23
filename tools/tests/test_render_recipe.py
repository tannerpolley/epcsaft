import hashlib
import sys
import tarfile
import tomllib

import yaml
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "packaging/conda-forge"))
from render_recipe import PLACEHOLDER, RECIPE, URL, render


def test_modes(tmp_path: Path) -> None:
    archive = tmp_path / "candidate with spaces.tar.gz"
    revision = "a" * 40
    with tarfile.open(archive, "w:gz", pax_headers={"comment": revision}) as stream:
        stream.add(RECIPE, arcname="epcsaft/recipe.yaml")
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    recipe = RECIPE.read_text()
    released = render(recipe, release_sha256=digest)
    local = render(recipe, local_archive=archive, expected_sha256=digest, revision=revision)
    assert URL in released and URL not in local
    assert f'path: "{archive.resolve().as_posix()}"' in local
    assert f'EPCSAFT_SOURCE_REVISION: "{revision}"' in local
    for text in (released, local):
        doc = yaml.safe_load(text)
        assert "outputs" not in doc and doc["package"]["name"] == "epcsaft"
        assert len(doc["source"]) == 1 and doc["context"]["source_sha256"] == digest
        assert PLACEHOLDER not in text
        root = RECIPE.parents[2] / "engine"
        engine = tomllib.loads((root / "pyproject.toml").read_text())
        pin = tomllib.loads((root / "rust-toolchain.toml").read_text())["toolchain"]["channel"]
        assert f"rust =={pin}" in doc["requirements"]["build"]
        assert engine["build-system"]["requires"][0].replace("==", " ==") in doc["requirements"]["host"]
        assert doc["about"]["license"] == engine["project"]["license"]
        expected = {n if n in {"LICENSE", "NOTICE"} else "engine/" + n for n in engine["project"]["license-files"]}
        assert set(doc["about"]["license_file"]) == expected | {"licenses/bundled-packets/**"}
    with pytest.raises(ValueError, match="revision mismatch"):
        render(recipe, local_archive=archive, expected_sha256=digest, revision="b" * 40)
    with pytest.raises(ValueError, match="mismatch"):
        render(recipe, local_archive=archive, expected_sha256="a" * 64)


@pytest.mark.parametrize("digest", ["abc", "A" * 64, "g" * 64])
def test_invalid_digest(digest: str) -> None:
    with pytest.raises(ValueError, match="64 lowercase"):
        render(RECIPE.read_text(), release_sha256=digest)


@pytest.mark.parametrize("replacement", ["", PLACEHOLDER * 2])
def test_placeholder_must_be_unique(replacement: str) -> None:
    with pytest.raises(ValueError, match="exactly one"):
        render(RECIPE.read_text().replace(PLACEHOLDER, replacement), release_sha256="a" * 64)


def test_missing_release_source() -> None:
    with pytest.raises(ValueError, match="first recipe source"):
        render(RECIPE.read_text().replace(URL, ""), release_sha256="a" * 64)


@pytest.mark.parametrize("override", [False, True])
def test_cargo_cache_only_changes_build_environment(tmp_path, override):
    import subprocess

    recipe = RECIPE.read_text()
    digest = "a" * 64
    plain = recipe.replace(PLACEHOLDER, f'  source_sha256: "{digest}"\n')
    assert render(recipe, release_sha256=digest) == plain
    assert "CARGO_HOME" not in recipe and "CARGO_TARGET_DIR" not in recipe
    cache = tmp_path / "cargo cache"
    target = tmp_path / "target clone" if override else cache / "target"
    args = ["--cargo-target-dir", target] if override else []
    output = tmp_path / "build-recipe.yaml"
    subprocess.run([sys.executable, RECIPE.with_name("render_recipe.py"), "--release-sha256", digest,
                    "--cargo-cache", cache, *args, "--output", output], check=True)
    expected = yaml.safe_load(plain)
    expected["build"]["script"]["env"].update(
        CARGO_HOME=(cache / "home").as_posix(), CARGO_TARGET_DIR=target.as_posix()
    )
    assert yaml.safe_load(output.read_text()) == expected


def test_cargo_target_requires_cache(tmp_path):
    with pytest.raises(ValueError, match="--cargo-target-dir requires --cargo-cache"):
        render(RECIPE.read_text(), release_sha256="a" * 64, cargo_target_dir=tmp_path)
