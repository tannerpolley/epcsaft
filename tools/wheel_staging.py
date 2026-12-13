"""Bind a repaired wheel to the candidate and exact third-party member paths.

Set SOURCE_DATE_EPOCH. --licenses-dir contains the STATIC files and any
dependency notices, all relative to licenses/third-party/. --dependencies
maps each non-Engine binary to origin, license (full License-File value),
source (basename) and source_sha256. The collector verifies the finished
wheel and replaces the original only after successful inspection.
"""
import argparse
import hashlib
import json
import shutil
import subprocess
import tarfile
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wheel_compliance import identity
from wheel_native import engine_members, native_inventory


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stage_boost(archive: Path, include: Path, notice: Path) -> None:
    """Both ARM builders already install CMake, which reads ZIP and tar.zst."""
    include.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=include.parent) as tmp:
        work = Path(tmp)
        subprocess.run(["cmake", "-E", "tar", "xf", archive.resolve(), "--", "pkg-*.tar.zst"], cwd=work, check=True)
        payload, = work.glob("pkg-*.tar.zst")
        subprocess.run(["cmake", "-E", "tar", "xf", payload, "--", "Library/include/boost",
                        "info/licenses/LICENSE_1_0.txt"], cwd=work, check=True)
        (work / "Library/include/boost").rename(include / "boost")
        shutil.copyfile(work / "info/licenses/LICENSE_1_0.txt", notice)


def stage(wheel: Path, archive: Path, commit: str, toolchain: str, licenses_dir: Path, dependencies: Path) -> None:
    with ZipFile(wheel) as repaired:
        target = identity(repaired)
        members = native_inventory(repaired, target["platform"], target["abi"])
    engine = set(engine_members(list(members), target["platform"], target["abi"]).values())
    prefix = f"epcsaft-{target['version']}"
    if archive.name != prefix + ".tar.gz":
        raise ValueError("candidate filename differs from repaired wheel")
    with tarfile.open(archive, "r:gz") as candidate:
        version = candidate.extractfile(f"{prefix}/engine/VERSION.txt")
        if (candidate.pax_headers.get("comment") != commit or version is None
                or version.read().decode().strip() != target["version"]):
            raise ValueError("candidate version or commit differs from repaired wheel")

    deps = json.loads(dependencies.read_bytes())
    if deps.keys() != members.keys() - engine:
        raise ValueError(f"unexpected or missing dependency paths: {sorted(deps.keys() ^ (members.keys() - engine))}")
    for name, row in deps.items():
        if row.keys() != {"origin", "license", "source", "source_sha256"}:
            raise ValueError(f"invalid dependency fields for {name}")
    source = dict(origin=f"epcsaft {commit}", license="LICENSE", source=archive.name, source_sha256=sha256(archive))
    rows = {name: dict(source if name in engine else deps[name], sha256=member["sha256"])
            for name, member in members.items()}
    with TemporaryDirectory() as tmp:
        inventory = Path(tmp) / "inventory.json"
        inventory.write_text(json.dumps(dict(commit=commit, toolchain=toolchain, members=rows)), encoding="utf-8")
        import_module("collect-wheel-licenses").collect(wheel, inventory=inventory, licenses_dir=licenses_dir)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--toolchain", required=True)
    parser.add_argument("--licenses-dir", type=Path, required=True)
    parser.add_argument("--dependencies", type=Path, required=True)
    stage(**vars(parser.parse_args()))
