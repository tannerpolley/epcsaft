"""Checks for installed packet admission and fail-closed package staging."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import epcsaft

REPO = Path(__file__).resolve().parents[2]
STAGER = REPO / "engine/tools/stage_bundled_packets.py"
ETHANOL = "packets/feos-gross-sadowski-2002/1"


def test_installed_packet_calculations(tmp_path: Path) -> None:
    subprocess.run([sys.executable, "-B", REPO / "tools/check-installed-packets.py"], cwd=tmp_path, check=True)
    root = epcsaft.installed_packet_root()
    with pytest.raises(FileNotFoundError, match="feos-gross-sadowski-2002"):
        epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2002/99", ["ethanol"])])
    with pytest.raises(epcsaft.ParameterError, match="no component benzene"):
        epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2002/1", ["benzene"])])


def test_staged_inventory_rejects_bad_bytes(tmp_path: Path) -> None:
    stage = tmp_path / "data"
    subprocess.run([sys.executable, "-B", STAGER, "stage", stage], check=True)
    verify = [sys.executable, "-B", str(STAGER), "verify", str(stage)]
    subprocess.run(verify, check=True)
    packet = stage / ETHANOL
    manifest = packet / "packet.toml"
    original = manifest.read_bytes()
    manifest.write_bytes(original + b"\n")
    mismatch = subprocess.run(verify, capture_output=True, text=True)
    assert mismatch.returncode != 0 and "differs from the allowlist" in mismatch.stderr
    manifest.write_bytes(original)
    payload = packet / "parameters/parameters.json"
    saved = payload.rename(tmp_path / payload.name)
    missing = subprocess.run(verify, capture_output=True, text=True)
    assert missing.returncode != 0 and "listed file is missing" in missing.stderr
    saved.rename(payload)
    (packet / "parameters/extra.json").write_text("{}", encoding="utf-8")
    extra = subprocess.run(verify, capture_output=True, text=True)
    assert extra.returncode != 0 and "unlisted files" in extra.stderr
    (packet / "parameters/extra.json").unlink()
    shutil.copytree(packet, packet.with_name("2"))
    other_version = subprocess.run(verify, capture_output=True, text=True)
    assert other_version.returncode != 0 and "Unexpected staged packet inventory" in other_version.stderr
