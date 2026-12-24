"""Checks for installed packet admission and fail-closed package staging."""

import json
import math
import os
import shutil
import subprocess
import sys
import tarfile
from collections.abc import Iterator
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path, PurePath, PureWindowsPath
from types import ModuleType
from typing import Self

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


def test_staged_packet_notices(tmp_path: Path, stager: ModuleType) -> None:
    stage = tmp_path / "data"
    licenses = tmp_path / "licenses"
    subprocess.run([sys.executable, "-B", STAGER, "stage", stage], check=True)
    subprocess.run([sys.executable, "-B", STAGER, "verify", stage, "--licenses", licenses], check=True)
    expected = (
        ("feos-gross-2005/1", ("sources/LICENSE",)),
        ("feos-gross-vrabec-2006/1", ("sources/LICENSE",)),
        ("feos-gross-sadowski-2001/1", ("packet.toml",)),
        ("feos-gross-sadowski-2002/1", ("packet.toml",)),
        ("feos-gross-sadowski-2002-binary/1", ("sources/LICENSE",)),
        ("iapws-2009-ice-ih/1", ("packet.toml",)),
        ("nasa-cea-condensed-thermochemistry/1", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
        ("nasa-glenn-2002-ideal-gas/1", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
        ("nasa-glenn-2002-ideal-gas/2", ("sources/LICENSE.txt", "sources/NOTICE.txt")),
        *((f"phreeqc-{name}/1", ("packet.toml", "sources/NOTICE.txt")) for name in (
            "barite", "bischofite", "brucite", "calcite", "calcium-sulfates", "celestite",
            "gaylussite", "halite", "pirssonite", "portlandite", "sodium-sulfates", "sylvite",
        )),
    )
    assert {ref for ref, _ in expected} == set(stager.selection())
    for ref, notices in expected:
        for notice in notices:
            relative = Path(ref) / notice
            assert (licenses / relative).read_bytes() == (stage / "packets" / relative).read_bytes()


@pytest.mark.parametrize("t", [273.15, 288.15, 298.15, 323.15, 348.15, 373.15])
def test_halite_analytical_law(t: float) -> None:
    from tests.native_inputs import solid_from_packet

    law = solid_from_packet("phreeqc-halite", 1, "halite").correlation
    assert law is not None
    # PHREEQC pitzer.dat, Halite -analytical_expression in log10 K.
    a, b, c, d, e, f = 159.605, 8.4294e-2, -3975.6, -66.857, 0.0, -4.9364e-5
    ln10 = math.log(10.0)
    terms = (a, b * t, c / t, d * math.log10(t), e / t**2, f * t**2)
    reference = ln10 * sum(terms)
    derivative = ln10 * (b - c / t**2 + d / (t * ln10) - 2 * e / t**3 + 2 * f * t)
    ln_k = law.a + law.b / t + law.c * math.log(t / law.reference_temperature) + law.d * t + law.e / t**2 + law.f * t**2
    slope = -law.b / t**2 + law.c / t + law.d - 2 * law.e / t**3 + 2 * law.f * t
    # The large source terms cancel. Scale the roundoff bound before cancellation.
    assert abs(ln_k - reference) <= 5e-15 * ln10 * sum(map(abs, terms))
    assert abs(slope - derivative) <= 5e-15


@pytest.fixture
def stager(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    spec = spec_from_file_location("stage_bundled_packets", STAGER)
    assert spec is not None and spec.loader is not None
    stager = module_from_spec(spec)
    with monkeypatch.context() as patch:
        patch.setattr(sys, "path", sys.path.copy())
        spec.loader.exec_module(stager)
    return stager


def test_packet_fingerprint_uses_posix_order(stager: ModuleType) -> None:
    class WindowsOrderPath(Path):
        def __lt__(self, other: PurePath) -> bool:
            return PureWindowsPath(self) < PureWindowsPath(other)

        def rglob(self, pattern: str, *, case_sensitive: bool | None = None, **kwargs: bool) -> Iterator[Self]:
            return iter(sorted(super().rglob(pattern, case_sensitive=case_sensitive, **kwargs)))

    ref = "feos-gross-sadowski-2002-binary/1"
    packet = WindowsOrderPath(stager.DATA / "packets" / ref)
    assert stager.validator.packet_fingerprint(packet) == stager.selection()[ref]["packet_fingerprint"]


def test_validate_packets_handles_cp1252_environment() -> None:
    env = {**os.environ, "PYTHONIOENCODING": "cp1252", "PYTHONUTF8": "0", "LC_ALL": "C"}
    result = subprocess.run(
        [sys.executable, REPO / "data/tools/validate_packets.py"],
        capture_output=True,
        text=True,
        encoding="cp1252",
        env=env,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "packet_validation: clean" in result.stdout


def test_dist_stamps_copied_and_generated_members(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    spec = spec_from_file_location("build_backend", STAGER.with_name("build_backend.py"))
    assert spec is not None and spec.loader is not None
    backend = module_from_spec(spec)
    spec.loader.exec_module(backend)
    # Exercise the real sdist writer without invoking a compiler for package metadata.
    (tmp_path / "METADATA").write_text("Name: epcsaft\n")
    monkeypatch.setattr(backend, "prepare_metadata_for_build_wheel", lambda *_: tmp_path)
    epoch = 1704067200
    monkeypatch.setenv("SOURCE_DATE_EPOCH", str(epoch))
    with tarfile.open(tmp_path / backend.build_sdist(tmp_path)) as archive:
        files = {member.name.split("/", 1)[1]: member.mtime for member in archive if member.isfile()}
        assert {
            "tools/validate_packets.py", "data/bundled/packet-index.json", f"data/bundled/{ETHANOL}/packet.toml",
        } <= files.keys()
        assert set(files.values()) == {epoch}


def test_staging_refuses_uncleared_packets(stager: ModuleType) -> None:
    packets = stager.selection()
    for ref in ("held-2014-strategy2/1", "held-2014-strategy2/2", "feos-esper-2023/1", "feos-rehner-2023/1"):
        assert ref not in packets
        if (stager.DATA / "packets" / ref).is_dir():  # Public archives omit Esper and Rehner.
            with pytest.raises(ValueError, match="inconsistent redistribution terms"):
                stager.validate_selected(stager.DATA, {ref: packets["phreeqc-sylvite/1"]})
    # The word "permits" in the IAPWS basis must not qualify as MIT.
    with pytest.raises(ValueError, match="inconsistent redistribution terms"):
        stager.validate_selected(stager.DATA, {"iapws-2009-ice-ih/1": packets["feos-gross-sadowski-2001/1"]})


def test_source_restriction_overrides_packet_license(stager: ModuleType, tmp_path: Path) -> None:
    ref = "phreeqc-sylvite/1"
    packet = tmp_path / "packets" / ref
    shutil.copytree(stager.DATA / "packets" / ref, packet)
    manifest = packet / "packet.toml"
    text = manifest.read_text(encoding="utf-8").replace('use_basis = "Citation', 'use_basis = "CC BY-NC 4.0. Citation')
    manifest.write_text(text, encoding="utf-8")
    entry = dict(stager.selection()[ref], packet_fingerprint=stager.validator.packet_fingerprint(packet))
    with pytest.raises(ValueError, match="inconsistent redistribution terms"):
        stager.validate_selected(tmp_path, {ref: entry})


def test_staging_requires_source_notices(stager: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    document = stager.read_json(stager.ALLOWLIST)
    monkeypatch.setattr(stager, "ALLOWLIST", tmp_path / "allowlist.json")
    entry = document["packets"]["phreeqc-sylvite/1"]
    entry["notices"].remove("sources/NOTICE.txt")
    stager.ALLOWLIST.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="missing notices"):
        stager.selection()
    entry["license"] = "LicenseRef-Public-Domain"
    stager.ALLOWLIST.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="No redistribution clearance"):
        stager.selection()


def test_staged_inventory_rejects_bad_bytes(tmp_path: Path, stager: ModuleType) -> None:
    stage = tmp_path / "data"
    subprocess.run([sys.executable, "-B", STAGER, "stage", stage], check=True)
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
    # Both the pure packet and its binary consumer must reject the missing staged input.
    for ref, error in (("feos-gross-sadowski-2002/1", "listed file is missing"),
                       ("feos-gross-sadowski-2002-binary/1", "derived source hash mismatch for feos-gross-sadowski-2002")):
        with pytest.raises(ValueError, match=error):
            stager.validate_selected(stage, {ref: stager.selection()[ref]})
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
