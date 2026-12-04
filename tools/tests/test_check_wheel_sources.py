"""The release gate must check every ABI, including the bytes named by the .dsc."""
import hashlib
import json
import sys
import tarfile
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_wheel_sources import verify


def wheel(path: Path, gcc_version: str) -> Path:
    components = [{"name": name, "version": version} for name, version in [
        ("epcsaft", "1.0"), ("libblas3", "3.12-1"), ("liblapack3", "3.12-1"), ("libgfortran5", gcc_version),
    ]]
    with ZipFile(path, "w") as archive:
        archive.writestr("epcsaft-1.0.dist-info/sboms/auditwheel.cdx.json", json.dumps({"components": components}))
    return path


def test_release_sources(tmp_path: Path) -> None:
    source_set = tmp_path / "release.tar.gz"
    members = {}
    for name, version in [("gcc-14", "14.2-1"), ("lapack", "3.12-1")]:
        upstream = version.split("-")[0]
        files = {f"{name}_{upstream}.orig.tar.gz": b"upstream", f"{name}_{version}.debian.tar.xz": b"patches"}
        rows = "".join(f" {hashlib.sha256(data).hexdigest()} {len(data)} {file}\n" for file, data in files.items())
        members.update(files)
        members[f"{name}_{version}.dsc"] = (
            f"Format: 3.0 (quilt)\nSource: {name}\nVersion: {version}\nChecksums-Sha256:\n{rows}"
        ).encode()

    def pack() -> None:
        with tarfile.open(source_set, "w:gz") as archive:
            for name, data in members.items():
                entry = tarfile.TarInfo(f"sources/ubuntu/{name}")
                entry.size = len(data)
                archive.addfile(entry, BytesIO(data))

    pack()
    original = wheel(tmp_path / "cp312.whl", "14.2-1")
    verify(source_set, [original])
    with pytest.raises(ValueError, match=r"gcc-14_14\.2-2\.dsc"):
        verify(source_set, [original, wheel(tmp_path / "cp314.whl", "14.2-2")])
    members["gcc-14_14.2.orig.tar.gz"] = b"tampered"
    pack()
    with pytest.raises(ValueError, match="incorrect SHA-256"):
        verify(source_set, [original])
    del members["gcc-14_14.2.orig.tar.gz"]
    pack()
    with pytest.raises(ValueError, match="missing or incorrect size"):
        verify(source_set, [original])
