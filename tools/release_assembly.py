# /// script
# requires-python = ">=3.13"
# dependencies = ["pyelftools==0.33", "pefile==2024.8.26", "macholib==1.16.4"]
# ///
"""Stage tested Engine distributions without merging same-named artifacts."""

import argparse
import json
import os
import re
import shutil
import tarfile
from importlib import import_module
from pathlib import Path
from zipfile import ZipFile

from check_wheel_sources import source_hashes, verify
from wheel_compliance import ABIS, PLATFORMS, identity
from wheel_native import engine_members, rust_wheel

builder = import_module("build-source-set")
sha = builder.sha
PYTHONS = {abi: f"{abi[2]}.{abi[3:]}" for abi in ABIS}
CONDA = {
    "linux-64": "manylinux_2_28_x86_64",
    "win-64": "win_amd64",
    "osx-arm64": "macosx_arm64",
    "osx-64": "macosx_x86_64",
}


def require_names(paths, expected):
    found = {path.name for path in paths}
    if found != expected:
        raise ValueError(f"missing {sorted(expected - found)}, unexpected {sorted(found - expected)}")


def check_archive(archive, commit, digest):
    if sha(archive) != digest:
        raise ValueError("candidate archive SHA-256 mismatch")
    with tarfile.open(archive, "r:gz") as tar:
        if tar.pax_headers.get("comment") != commit:
            raise ValueError("candidate archive commit mismatch")


def collect(inputs, version, cache):
    """Keep each matrix cell separate until its own wheel identity has been checked."""
    cache.mkdir()
    wheels = []
    expected = {f"dist-wheel-{python}-{platform}": (abi, platform)
                for abi, python in PYTHONS.items() for platform in PLATFORMS}
    require_names(inputs.glob("dist-wheel-*"), expected.keys())
    for name, (abi, platform) in expected.items():
        artifact = inputs / name
        files = list((artifact / "dist").iterdir())
        if len(files) != 1:
            raise ValueError(f"expected one wheel in {name}, found {len(files)}")
        wheel, = files
        with ZipFile(wheel) as package:
            row = identity(package)
            if not rust_wheel(package):
                raise ValueError(f"legacy Engine wheel in current release: {wheel.name}")
        if (row["version"], row["abi"], row["platform"]) != (version, abi, platform):
            raise ValueError(f"{wheel.name} does not match {name}")
        wheels.append(wheel)
        for source in (artifact / "wheel-sources").rglob("*"):
            if source.is_file():
                dest = cache / source.name
                if dest.exists():
                    if sha(source) != sha(dest):
                        raise ValueError(f"conflicting source archives: {source.name}")
                else:
                    shutil.copyfile(source, dest)
    return wheels


def assemble(inputs, version, commit, digest, tag):
    archive = inputs / "candidate-source" / f"epcsaft-{version}.tar.gz"
    check_archive(archive, commit, digest)
    sdist = inputs / "dist-sdist" / archive.name
    require_names(sdist.parent.iterdir(), {archive.name})
    wheels = collect(inputs, version, Path("source-cache"))
    bundle = Path("bundle")
    source_set = bundle / f"epcsaft-{version}-source-set.tar.gz"
    if tag:
        release = json.loads((bundle / "release.json").read_text())
        if (release["tag"], release["commit"], release["archive_sha256"], release["source_set_sha256"],
            release["sdist_sha256"]) != (tag, commit, digest, sha(source_set), sha(sdist)):
            raise ValueError("tag build differs from reviewed release")
    else:
        builder.build(archive, commit, wheels, bundle, int(os.environ["SOURCE_DATE_EPOCH"]),
                      Path("source-cache"))
    # A standalone rebuild must match the exact wheel inventory inside the published set.
    rows = verify(source_set, wheels, complete=True)
    if any(row["commit"] != commit for row in rows.values()) or source_hashes(rows)[archive.name] != digest:
        raise ValueError("wheel commit or archive mismatch")
    dist = Path("dist")
    dist.mkdir()
    for path in [sdist, *wheels]:
        shutil.copyfile(path, dist / path.name)


def conda_packages(inputs, version, commit, digest):
    require_names(inputs.glob("conda-packages-*"), {f"conda-packages-{p}" for p in CONDA})
    records = []
    for platform, target in CONDA.items():
        folder = inputs / f"conda-packages-{platform}"
        rows = json.loads((folder / "packages.json").read_text())
        if sorted(row["python"] for row in rows) != sorted(PYTHONS.values()):
            raise ValueError(f"incomplete or duplicate Python variants for {platform}")
        require_names(folder.iterdir(), {"packages.json", "SHA256SUMS", *(row["filename"] for row in rows)})
        checksums = []
        for row in rows:
            abi = row["python"].replace(".", "")
            name = row["filename"]
            if not re.fullmatch(rf"epcsaft-{re.escape(version)}-py{abi}h[\w.-]+\.conda", name):
                raise ValueError(f"incorrect package name for Python {row['python']}: {name}")
            if (row["version"], row["platform"], row["revision"], row["archive_sha256"], row["sha256"]) != (
                version, platform, commit, digest, sha(folder / name)
            ):
                raise ValueError(f"package identity or digest mismatch: {name}")
            images = row.get("images")
            if not isinstance(images, dict) or not images or any(
                not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{64}", value)
                for value in images.values()
            ):
                raise ValueError(f"missing or invalid image SHA-256 evidence: {name}")
            engine_members(list(images), target, f"cp{abi}", rust=True)
            checksums.append(f"{row['sha256']}  {name}\n")
            record = {k: row[k] for k in ("platform", "python", "filename", "sha256")}
            records.append(record | {"images": dict(sorted(images.items()))})
        if (folder / "SHA256SUMS").read_bytes() != "".join(checksums).encode("ascii"):
            raise ValueError(f"package SHA256SUMS mismatch: {platform}")
    return records


def stage(inputs, version, commit, digest, tag):
    assets = Path("assets")
    dist = inputs / "python-dist"
    record = json.loads((inputs / "linux-release-wheel/release.json").read_text())
    if (record["commit"], record["tag"]) != (commit, tag):
        raise ValueError("qualification commit or tag mismatch")
    packages = conda_packages(inputs, version, commit, digest)
    bundle = inputs / "release-source-set"
    archive = bundle / f"epcsaft-{version}.tar.gz"
    check_archive(archive, commit, digest)
    source_set = bundle / f"epcsaft-{version}-source-set.tar.gz"
    source_set_digest = builder.check_archive_sums(archive, source_set)
    rows = verify(source_set, list(dist.glob("*.whl")), complete=True)
    if json.loads((bundle / "wheels.json").read_text()) != rows:
        raise ValueError("published wheel inventory differs from source set")
    primary = rows[f"{version}/cp313/manylinux_2_28_x86_64"]
    if primary["commit"] != commit or source_hashes(rows)[archive.name] != digest:
        raise ValueError("release commit or archive differs from wheels")
    require_names(dist.iterdir(), {archive.name, *(r["wheel"] for r in rows.values())})
    assets.mkdir()
    for path in (archive, source_set, bundle / "SHA256SUMS", bundle / "wheels.json"):
        shutil.copyfile(path, assets / path.name)
    wheels = []
    for _, row in sorted(rows.items()):
        name = row["wheel"]
        shutil.copyfile(dist / name, assets / name)
        (assets / (name + ".sha256")).write_text(f"{row['sha256']}  {name}\n")
        wheels.append({k: row[k] for k in ("version", "abi", "platform", "wheel", "tags", "sha256")})
    release = {"commit": commit, "tag": tag, "wheels": wheels, "conda": packages, "archive_sha256": digest,
                   "source_set_sha256": source_set_digest, "sdist_sha256": sha(dist / archive.name),
                   "qualification_toolchain": record["toolchain"]}
    release.update({k: primary[k] for k in ("wheel", "tags", "sha256", "toolchain")})
    (assets / "release.json").write_text(json.dumps(release, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("assemble", "stage"))
    parser.add_argument("--commit", required=True)
    parser.add_argument("--digest", required=True)
    parser.add_argument("--tag", default="")
    args = parser.parse_args()
    operation = assemble if args.mode == "assemble" else stage
    operation(Path("inputs"), (builder.ROOT / "engine/VERSION.txt").read_text().strip(),
              args.commit, args.digest, args.tag)
