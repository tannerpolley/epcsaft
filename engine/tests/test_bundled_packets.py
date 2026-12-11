"""Checks for installed packet admission and fail-closed package staging."""

import os
import shutil
import subprocess
import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
STAGER = REPO / "engine/tools/stage_bundled_packets.py"
ETHANOL = "packets/feos-gross-sadowski-2002/1"


def test_installed_packet_calculations(tmp_path: Path) -> None:
    import epcsaft

    env = {**os.environ, "PYTHONIOENCODING": "cp1252"}
    subprocess.run([sys.executable, "-B", REPO / "tools/check-installed-packets.py"], cwd=tmp_path, env=env, check=True)
    root = epcsaft.installed_packet_root()
    with pytest.raises(FileNotFoundError, match="feos-gross-sadowski-2002"):
        epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2002/99", ["ethanol"])])
    with pytest.raises(epcsaft.ParameterError, match="no component benzene"):
        epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2002/1", ["benzene"])])


def test_staged_packet_notices(tmp_path: Path) -> None:
    stage = tmp_path / "data"
    licenses = tmp_path / "licenses"
    subprocess.run([sys.executable, "-B", STAGER, "stage", stage], check=True)
    subprocess.run([sys.executable, "-B", STAGER, "verify", stage, "--licenses", licenses], check=True)
    for ref, notices in (
        ("feos-gross-sadowski-2001/1", ("packet.toml",)),
        ("feos-gross-sadowski-2002/1", ("packet.toml",)),
        ("feos-gross-sadowski-2002-binary/1", ("sources/LICENSE",)),
        ("nasa-cea-condensed-thermochemistry/1", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
        ("nasa-glenn-2002-ideal-gas/1", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
        ("nasa-glenn-2002-ideal-gas/2", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
    ):
        for notice in notices:
            relative = Path(ref) / notice
            assert (licenses / relative).read_bytes() == (stage / "packets" / relative).read_bytes()


def test_staged_inventory_rejects_bad_bytes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    stage = tmp_path / "data"
    subprocess.run([sys.executable, "-B", STAGER, "stage", stage], check=True)
    spec = spec_from_file_location("stage_bundled_packets", STAGER)
    assert spec is not None and spec.loader is not None
    stager = module_from_spec(spec)
    with monkeypatch.context() as patch:
        patch.setattr(sys, "path", sys.path.copy())
        spec.loader.exec_module(stager)
    stager.verify_staged(stage)
    packet = stage / ETHANOL
    manifest = packet / "packet.toml"
    original = manifest.read_bytes()
    manifest.write_bytes(original + b"\n")
    with pytest.raises(ValueError, match="differs from the allowlist"):
        stager.verify_staged(stage)
    manifest.write_bytes(original)
    payload = packet / "parameters/parameters.json"
    saved = payload.rename(tmp_path / payload.name)
    with pytest.raises(ValueError, match="listed file is missing"):
        stager.verify_staged(stage)
    saved.rename(payload)
    (packet / "parameters/extra.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="unlisted files"):
        stager.verify_staged(stage)
    (packet / "parameters/extra.json").unlink()
    shutil.copytree(packet, packet.with_name("2"))
    with pytest.raises(ValueError, match="Unexpected staged packet inventory"):
        stager.verify_staged(stage)
    shutil.rmtree(packet.with_name("2"))
    index_path = stage / "packet-index.json"
    original_index = index_path.read_bytes()
    assert b'"64-17-5"' in original_index
    index_path.write_bytes(original_index.replace(b'"64-17-5"', b'"123-45-6"', 1))
    with pytest.raises(ValueError, match="differs from allowlist"):
        stager.verify_staged(stage)
    index_path.write_bytes(original_index)
    stray_dir = tmp_path / "tests" / "cases" / "stray"
    stray_dir.mkdir(parents=True)
    (stray_dir / "packet.toml").write_bytes(b"packet_id = 'stray'\n")
    mismatch = subprocess.run(
        [sys.executable, "-B", STAGER, "verify", stage, "--archive-root", tmp_path],
        capture_output=True,
        text=True,
    )
    assert mismatch.returncode != 0 and "Archive packet manifests mismatch" in mismatch.stderr
    (stray_dir / "packet.toml").unlink()
    (stray_dir / "packet.toml").symlink_to(manifest)
    with pytest.raises(ValueError, match="Symlinked packet manifests"):
        stager.verify_staged(stage, archive_root=tmp_path)
    shutil.rmtree(tmp_path / "tests")
    stager.verify_staged(stage, archive_root=tmp_path)
