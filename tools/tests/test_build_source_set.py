import hashlib
import importlib.util
import io
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest
from test_check_wheel_sources import verify, wheel

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
spec = importlib.util.spec_from_file_location("build_source_set", TOOLS / "build-source-set.py")
assert spec and spec.loader
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)


def tarball(path: Path, members: dict[str, bytes], *, commit: str | None = None) -> None:
    with tarfile.open(path, "w:gz", pax_headers={"comment": commit} if commit else None) as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


def test_live_pins_reordered_keys_and_drift(tmp_path: Path) -> None:
    sources = builder.pins(builder.ROOT)
    assert len(sources) == 9
    for pattern in (
        "tools/build-*.sh",
        "engine/build/subprojects/*.wrap",
        "packaging/conda-forge/recipe.yaml",
        "engine/pyproject.toml",
    ):
        for src in builder.ROOT.glob(pattern):
            dst = tmp_path / src.relative_to(builder.ROOT)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
    recipe = tmp_path / "packaging/conda-forge/recipe.yaml"
    reordered, count = re.subn(
        r"^  - (url: [^\n]+)\n    (sha256: [^\n]+)", r"  - \2\n    \1", recipe.read_text(), flags=re.MULTILINE
    )
    assert count > 1
    recipe.write_text(reordered)
    assert builder.pins(tmp_path) == sources
    assert "UNSET_FILL_AT_RELEASE" not in builder.render(reordered, release_sha256="a" * 64)
    for path, old, new, error in [
        ("engine/pyproject.toml", "nanobind==", "nanobind>=", "nanobind"),
        ("engine/build/subprojects/highs.wrap", "source_hash = ", "source_hash = 0", "highs"),
        ("tools/build-ipopt.sh", "version=3.", "version=4.", "Ipopt"),
    ]:
        file = tmp_path / path
        original = file.read_text()
        file.write_text(original.replace(old, new))
        with pytest.raises(ValueError, match=error):
            builder.pins(tmp_path)
        file.write_text(original)


def test_offline_build(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cache = tmp_path / "cache"
    cache.mkdir()
    version = (builder.ROOT / "engine/VERSION.txt").read_text().strip()
    prefix = f"epcsaft-{version}"
    archive = tmp_path / (prefix + ".tar.gz")
    tarball(archive, {prefix + "/engine/VERSION.txt": version.encode()})
    tarball(
        cache / "HiGHS-test.tar.gz",
        {"highs/extern/pdqsort/license.txt": b"pdq", "highs/highs/io/filereaderlp/LICENSE": b"lp"},
    )
    tarball(
        cache / "nanobind-test.tar.gz",
        {
            "nb/LICENSE": b"nanobind",
            "nb/ext/robin_map/include/tsl/robin_map.h": b"/* license */\n#ifndef HEADER",
        },
    )
    monkeypatch.setattr(
        builder, "pins", lambda root: {f.name: ("offline", builder.sha(f)) for f in cache.iterdir()}
    )
    ubuntu = tmp_path / "deb-src"
    ubuntu.mkdir()
    for source, v in [("gcc-14", "14.2-1"), ("lapack", "3.12-1")]:
        rows = []
        for suffix in (v.split("-")[0] + ".orig.tar.gz", v + ".debian.tar.xz"):
            name = source + "_" + suffix
            data = name.encode()
            (ubuntu / name).write_bytes(data)
            rows.append(f" {hashlib.sha256(data).hexdigest()} {len(data)} {name}")
        (ubuntu / f"{source}_{v}.dsc").write_text(
            f"Format: 3.0 (quilt)\nSource: {source}\nVersion: {v}\nChecksums-Sha256:\n"
            + "\n".join(rows)
            + "\n"
        )
    wheels = [wheel(tmp_path, f"cp{abi}", "14.2-1") for abi in (312, 313, 314)]
    bundles = []
    for n in range(2):
        output = tmp_path / str(n)
        builder.build(archive, "a" * 40, wheels, output, 123456, ubuntu, cache)
        bundle = output / (prefix + "-source-set.tar.gz")
        bundles.append(bundle.read_bytes())
        verify(bundle, wheels)
        with pytest.raises(ValueError, match="14.2-2"):
            verify(bundle, [*wheels[:-1], wheel(tmp_path / "bad", "cp314", "14.2-2")])
        with tarfile.open(bundle) as tar:
            tar.extractall(output, filter="data")
        inner = output / "source-set"
        assert (output / "rendered-recipe.yaml").read_bytes() == (inner / "recipe/recipe.yaml").read_bytes()
        for cwd in (inner, output):
            subprocess.run(["sha256sum", "--check", "--strict", "SHA256SUMS"], cwd=cwd, check=True)
    assert bundles[0] == bundles[1]

    # Damage the copied candidate, leaving the verified input and inner bundle intact.
    copyfile = shutil.copyfile
    corrupted = tmp_path / "corrupt"

    def damage_copy(src: Path, dst: Path, **kwargs: bool) -> Path:
        saved = copyfile(src, dst, **kwargs)
        if dst == corrupted / archive.name:
            dst.write_bytes(b"truncated during copy")
        return saved

    monkeypatch.setattr(shutil, "copyfile", damage_copy)
    with pytest.raises(ValueError, match="outer SHA256SUMS"):
        builder.build(archive, "a" * 40, wheels, corrupted, 123456, ubuntu, cache)
