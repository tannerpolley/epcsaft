"""Engine release wheel identity, PEP 639 notices and native provenance."""
import base64
import csv
import hashlib
import json
import re
import sys
import tomllib
from email.parser import BytesParser
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wheel_native import engine_members, native_image, native_inventory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine/tools"))
from stage_bundled_packets import notice_paths, selection, verify_staged

ROOT = Path(__file__).resolve().parents[1]
ABIS = ("cp312", "cp313", "cp314")
PLATFORMS = ("manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "win_amd64", "macosx_arm64", "macosx_x86_64")
HISTORICAL = "manylinux_2_39_x86_64"
SHARED = {"libblas3": "libblas", "liblapack3": "liblapack", "libgfortran5": "libgfortran"}
STATIC = {
    "NOTICE", "Ipopt", "MUMPS", "CeCILL-C_V1-en.txt", "CeCILL-C_V1-fr.txt", "PORD",
    "MUMPS-AMD", "MUMPS-LAPACK", "HiGHS", "pdqsort", "filereaderlp", "CppAD", "CppAD-EPL",
    "Eigen", "Eigen-MPL-2.0", "Ceres", "nanobind", "robin-map", "NIST", "ASL-funcadd", "ASL-stdio1",
}


def identity(archive: ZipFile) -> dict:
    wheel = Path(archive.filename).name
    match = re.fullmatch(r"epcsaft-(\d+\.\d+\.\d+)-(cp\d+)-\2-([a-z0-9_.]+)\.whl", wheel)
    if not match:
        raise ValueError(f"invalid Engine wheel filename: {wheel}")
    version, abi, targets = match.groups()
    info = f"epcsaft-{version}.dist-info"
    metadata = BytesParser().parsebytes(archive.read(f"{info}/METADATA"))
    if metadata.get_all("Name") != ["epcsaft"] or metadata.get_all("Version") != [version]:
        raise ValueError(f"METADATA differs from {wheel}")
    tags = sorted(BytesParser().parsebytes(archive.read(f"{info}/WHEEL")).get_all("Tag", []))
    if len(set(tags)) != len(tags) or tags != sorted(f"{abi}-{abi}-{t}" for t in targets.split(".")):
        raise ValueError(f"WHEEL tags differ from {wheel}: {tags}")
    platforms = {re.sub(r"^macosx_\d+_\d+_", "macosx_", t) for t in targets.split(".")}
    # auditwheel can include an older compatible policy alongside the requested floor.
    for floor in platforms.intersection(PLATFORMS):
        if floor.startswith("manylinux_2_28_"):
            arch = floor.removeprefix("manylinux_2_28_")
            aliases = {f"manylinux_2_{minor}_{arch}" for minor in range(5, 28)}
            aliases.add(f"manylinux2014_{arch}")
            if arch == "x86_64":
                aliases.update({"manylinux1_x86_64", "manylinux2010_x86_64"})
            platforms -= aliases
    if len(platforms) != 1 or abi not in ABIS or not platforms <= {*PLATFORMS, HISTORICAL}:
        raise ValueError(f"unsupported or mixed target: {wheel}")
    platform = platforms.pop()
    if platform.startswith("macosx") and platform in targets.split("."):
        raise ValueError(f"missing macOS deployment target: {wheel}")
    return {"version": version, "abi": abi, "platform": platform, "wheel": wheel, "tags": tags}


def _record_digest(sha256: bytes) -> str:
    return "sha256=" + base64.urlsafe_b64encode(sha256).rstrip(b"=").decode()


def record_hash(data: bytes) -> str:
    return _record_digest(hashlib.sha256(data).digest())


def verify_record(archive: ZipFile, *, native_data=None) -> dict[str, str]:
    names = [name for name in archive.namelist() if not name.endswith("/")]
    (record,) = [name for name in names if name.endswith(".dist-info/RECORD")]
    rows = list(csv.reader(archive.read(record).decode().splitlines()))
    if sorted(row[0] for row in rows) != sorted(names) or len(names) != len(set(names)):
        raise ValueError("duplicate or missing wheel RECORD members")
    hashes = {}
    for path, digest, size in rows:
        if path == record and not (digest or size):
            continue
        if "\\" in path or ":" in path or ".." in PurePosixPath(path).parts or path.startswith("/"):
            raise ValueError(f"invalid RECORD path: {path}")
        data = archive.read(path)
        sha256 = hashlib.sha256(data).digest()
        if (digest, size) != (_record_digest(sha256), str(len(data))):
            raise ValueError(f"incorrect RECORD entry for {path}")
        if native_data is not None and native_image(path, data[:4]):
            native_data[path] = data, sha256.hex()
        hashes[path] = digest
    return hashes


def historical_components(archive: ZipFile) -> list[dict]:
    (sbom,) = (n for n in archive.namelist() if n.endswith(".dist-info/sboms/auditwheel.cdx.json"))
    components = json.loads(archive.read(sbom))["components"]
    if sorted(c["name"] for c in components) != sorted(["epcsaft", *SHARED]):
        raise ValueError(f"unexpected SBOM components: {components}")
    return components


def check_inventory(archive: ZipFile, target: dict) -> dict:
    members = native_inventory(archive, target["platform"], target["abi"])
    if target["platform"] == HISTORICAL:
        historical_components(archive)
        bundled = [PurePosixPath(n).name for n in archive.namelist() if n.startswith("epcsaft.libs/") and not n.endswith("/")]
        for stem in SHARED.values():
            if sum(bool(re.fullmatch(stem + r"-[0-9a-f]+\.so\.\d+(\.\d+)*", n)) for n in bundled) != 1:
                raise ValueError(f"expected one bundled {stem} in {bundled}")
        if len(bundled) != len(SHARED):
            raise ValueError(f"unexpected bundled libraries: {bundled}")
    return members


def verify_provenance(target: dict, members: dict, provenance: dict, headers: list[str]) -> None:
    if not re.fullmatch("[0-9a-f]{40}", provenance["commit"]) or not provenance["toolchain"].strip():
        raise ValueError("missing source commit or toolchain")
    if members.keys() != provenance["members"].keys():
        raise ValueError("native inventory differs from repaired wheel")
    engine = engine_members(list(members), target["platform"], target["abi"])
    candidate = f"epcsaft-{target['version']}.tar.gz"
    for name, row in provenance["members"].items():
        source = row["source"]
        if (not row["origin"].strip() or row["license"] not in headers
                or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+~-]*", source)
                or not re.fullmatch("[a-f0-9]{64}", row["source_sha256"])):
            raise ValueError(f"missing origin, license or source for {name}")
        if row["sha256"] != members[name]["sha256"]:
            raise ValueError(f"repaired binary SHA-256 differs for {name}")
        if (name in engine.values()) != (source == candidate):
            raise ValueError(f"wrong corresponding source for {name}")
        if source == candidate and row["license"] != "LICENSE":
            raise ValueError(f"wrong Engine license for {name}")
        if source != candidate and not row["license"].startswith("third-party/"):
            raise ValueError(f"missing third-party license for {name}")
        members[name].update({k: row[k] for k in ("origin", "license", "source", "source_sha256")})
    target.update(commit=provenance["commit"], toolchain=provenance["toolchain"], members=members)


def verify_licenses(archive: ZipFile) -> tuple[dict, dict[str, str]]:
    record = verify_record(archive)
    target = identity(archive)
    info = f"epcsaft-{target['version']}.dist-info"
    metadata = BytesParser().parsebytes(archive.read(f"{info}/METADATA"))
    project = tomllib.loads((ROOT / "engine/pyproject.toml").read_text())["project"]
    if metadata.get_all("License-Expression") != [project["license"]]:
        raise ValueError("wheel license expression differs from engine/pyproject.toml")
    for name in project["license-files"]:
        base = ROOT if name in {"LICENSE", "NOTICE"} else ROOT / "engine"
        if archive.read(f"{info}/licenses/{name}") != (base / name).read_bytes():
            raise ValueError(f"wheel {name} differs from repository copy")
    headers = metadata.get_all("License-File", [])
    required = STATIC | (SHARED.keys() if target["platform"] == HISTORICAL else set())
    # wider_scalar.hpp uses Boost when LDBL_MANT_DIG differs from 64.
    if target["platform"] in {"win_amd64", "macosx_arm64", "manylinux_2_28_aarch64"}:
        required.add("Boost")
    expected = {f"third-party/{name}" for name in required} | set(project["license-files"])
    if missing := expected.difference(headers):
        raise ValueError(f"missing License-File headers: {sorted(missing)}")
    for name in headers:
        if not archive.read(f"{info}/licenses/{name}").strip():
            raise ValueError(f"empty license: {name}")
    for notice in notice_paths(selection()):
        relative = notice.as_posix()
        license_file = f"third-party/bundled-packets/{relative}"
        if license_file not in headers or (
            archive.read(f"{info}/licenses/{license_file}") != archive.read(f"epcsaft/data/packets/{relative}")
        ):
            raise ValueError(f"Missing or changed wheel license: {license_file}")
    with TemporaryDirectory() as tmp:
        archive.extractall(tmp, [p for p in archive.namelist() if p.startswith("epcsaft/data/")])
        verify_staged(Path(tmp) / "epcsaft/data")
    members = check_inventory(archive, target)
    if target["platform"] != HISTORICAL:
        provenance = json.loads(archive.read(f"{info}/epcsaft-native.json"))
        verify_provenance(target, members, provenance, headers)
    return target, record
