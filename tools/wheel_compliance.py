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

from wheel_native import engine_members, native_image, native_inventory, rust_wheel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine/tools"))
from stage_bundled_packets import notice_paths, selection, verify_staged

ROOT = Path(__file__).resolve().parents[1]
ABIS = ("cp312", "cp313", "cp314")
PLATFORMS = ("manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "win_amd64", "macosx_arm64", "macosx_x86_64")
HISTORICAL = "manylinux_2_39_x86_64"
SHARED = {"libblas3": "libblas", "liblapack3": "liblapack", "libgfortran5": "libgfortran"}


def cargo_sources(lock: bytes) -> dict[str, str]:
    """All registry inputs, including conditional dependencies, pinned by the shipped lock."""
    crates = {}
    for package in tomllib.loads(lock.decode())["package"]:
        if "source" not in package:
            if not package["name"].startswith("epcsaft-"):
                raise ValueError("unexpected local Cargo dependency")
            continue
        name = f"{package['name']}-{package['version']}.crate"
        if (package["source"] != "registry+https://github.com/rust-lang/crates.io-index"
                or not re.fullmatch(r"[a-zA-Z0-9_.+-]+", name) or name in crates
                or not re.fullmatch(r"[0-9a-f]{64}", package.get("checksum", ""))):
            raise ValueError(f"unverified Cargo source: {name}")
        crates[name] = package["checksum"]
    if not crates:
        raise ValueError("empty Cargo dependency inventory")
    return crates


def rust_inputs(lock: bytes, toolchain: bytes) -> dict:
    return {
        "cargo_lock_sha256": hashlib.sha256(lock).hexdigest(),
        "toolchain_sha256": hashlib.sha256(toolchain).hexdigest(),
        "rust_version": tomllib.loads(toolchain.decode())["toolchain"]["channel"],
        "crates": cargo_sources(lock),
    }


def checkout_inputs() -> dict:
    return rust_inputs((ROOT / "engine/rust/Cargo.lock").read_bytes(),
                       (ROOT / "engine/rust-toolchain.toml").read_bytes())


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
    if len(platforms) != 1 or abi not in ABIS or not platforms <= {*PLATFORMS, HISTORICAL, "linux_x86_64", "linux_aarch64"}:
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


def verify_provenance(target: dict, members: dict, provenance: dict, headers: list[str]) -> None:
    if not re.fullmatch("[0-9a-f]{40}", provenance["commit"]) or not provenance["toolchain"].strip():
        raise ValueError("missing source commit or toolchain")
    if members.keys() != provenance["members"].keys():
        raise ValueError("native inventory differs from repaired wheel")
    engine = engine_members(list(members), target["platform"], target["abi"], rust=True)
    if provenance.get("rust") != checkout_inputs():
        raise ValueError("wheel Cargo lock, toolchain or crate inventory differs from checkout")
    target["rust"] = provenance["rust"]
    candidate = f"epcsaft-{target['version']}.tar.gz"
    for name, row in provenance["members"].items():
        source = row["source"]
        if (not row["origin"].strip() or row["license"] not in headers
                or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+~-]*", source)
                or not re.fullmatch("[a-f0-9]{64}", row["source_sha256"])):
            raise ValueError(f"missing origin, license or source for {name}")
        if row["sha256"] != members[name]["sha256"]:
            raise ValueError(f"repaired binary SHA-256 differs for {name}")
        if name not in engine.values() or source != candidate:
            raise ValueError(f"wrong corresponding source for {name}")
        if row["license"] != "LICENSE" or row["origin"] != f"epcsaft {provenance['commit']}":
            raise ValueError(f"wrong Engine license for {name}")
        members[name].update({k: row[k] for k in ("origin", "license", "source", "source_sha256")})
    target.update(commit=provenance["commit"], toolchain=provenance["toolchain"], members=members)


def verify_licenses(archive: ZipFile) -> tuple[dict, dict[str, str]]:
    record = verify_record(archive)
    target = identity(archive)
    if target["platform"] not in PLATFORMS or not rust_wheel(archive):
        raise ValueError("expected a current Rust distribution wheel")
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
    expected = set(project["license-files"]) | {
        f"third-party/bundled-packets/{p.as_posix()}" for p in notice_paths(selection())
    }
    if sorted(headers) != sorted(expected):
        raise ValueError("unexpected, duplicate or missing License-File headers")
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
    members = native_inventory(archive, target["platform"], target["abi"])
    provenance = json.loads(archive.read(f"{info}/epcsaft-native.json"))
    verify_provenance(target, members, provenance, headers)
    return target, record
