"""Materialize the reviewed packet selection for Meson and verify its inventory."""

import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import tomllib
from importlib import import_module
from pathlib import Path

ENGINE = Path(__file__).resolve().parents[1]
DATA = ENGINE.parent / "data"
ALLOWLIST = ENGINE / "data" / "bundled-packets.json"
# Match the reviewed use basis, including the scope of each custom LicenseRef.
# The Ice Ih packet reuses the molar mass from the bundled NASA CEA distribution.
LICENSE_TERMS = {
    "MIT": (r"\bMIT\b", set()),
    "Apache-2.0": (r"\bApache[- ]2\.0\b", {"sources/LICENSE.txt", "sources/NOTICE.txt"}),
    "LicenseRef-USGS-PHREEQC": (
        r"USGS PHREEQC Version 3 public-domain database/pitzer\.dat", {"packet.toml", "sources/NOTICE.txt"},
    ),
    "LicenseRef-IAPWS-2009 AND Apache-2.0": (
        r"IAPWS permits republication with attribution to the International Association for the Properties of Water and Steam",
        {"packet.toml"},
    ),
}
VALIDATOR = ENGINE / "tools" / "validate_packets.py"
if not VALIDATOR.is_file():
    VALIDATOR = DATA / "tools" / "validate_packets.py"
sys.path.insert(0, str(VALIDATOR.parent))
validator = import_module("validate_packets")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def allowlist():
    document = read_json(ALLOWLIST)
    if set(document) != {"metadata_sha256", "packets"}:
        raise ValueError("Bundled allowlist must declare only metadata_sha256 and packets")
    metadata = document["metadata_sha256"]
    if set(metadata) != {"packet-index.json", "packet-locks.json"} or any(
        not re.fullmatch(r"[0-9a-f]{64}", digest) for digest in metadata.values()
    ):
        raise ValueError("Bundled allowlist has invalid metadata_sha256 digests")
    packets = document["packets"]
    if not packets:
        raise ValueError("No bundled packets selected")
    for ref, entry in packets.items():
        if not re.fullmatch(r"[a-z0-9][a-z0-9-]*/[1-9][0-9]*", ref):
            raise ValueError(f"Invalid bundled packet version: {ref!r}")
        if entry["license"] not in LICENSE_TERMS or not entry["rights_basis"].strip():
            raise ValueError(f"No redistribution clearance for {ref}")
        if not re.fullmatch(r"[0-9a-f]{64}", entry["packet_fingerprint"]):
            raise ValueError(f"Invalid fingerprint for {ref}")
        _, required = LICENSE_TERMS[entry["license"]]
        if not entry["notices"] or not required.issubset(entry["notices"]) or any(
            Path(notice).is_absolute() or ".." in Path(notice).parts for notice in entry["notices"]
        ):
            raise ValueError(f"Invalid or missing notices for {ref}")
    if "iapws-2009-ice-ih/1" in packets and "nasa-cea-condensed-thermochemistry/1" not in packets:
        raise ValueError("Ice Ih requires the NASA CEA license and notice")
    return document, packets, metadata


def selection():
    _, packets, _ = allowlist()
    return packets


def notice_paths(packets):
    for ref, entry in packets.items():
        for notice in entry["notices"]:
            yield Path(ref) / notice


def selected_locks(data, packets):
    locks = read_json(data / "packet-locks.json")
    chosen = []
    for lock in locks["packets"]:
        ref = f'{lock["packet_id"]}/{lock["packet_version"]}'
        if ref not in packets:
            continue
        if (lock["packet_fingerprint"] != packets[ref]["packet_fingerprint"]
                or lock["packet_path"] != f"data/packets/{ref}"
                or lock["materialization"] != "byte-for-byte"):
            raise ValueError(f"Bundled packet {ref} disagrees with its Data lock")
        chosen.append(lock)
    if sorted(packets) != sorted(f'{lock["packet_id"]}/{lock["packet_version"]}' for lock in chosen):
        raise ValueError("Bundled packet selection has missing or duplicate Data locks")
    return {**locks, "packets": chosen}


def selected_index(data, packets):
    index = read_json(data / "packet-index.json")
    components = set()
    for ref in packets:
        for path in (data / "packets" / ref / "parameters").glob("*.json"):
            document = read_json(path)
            if document["schema"] == "epcsaft.parameters":
                components.update(record["component_id"] for record in document["components"])
    species = []
    for row in index["species"]:
        ids = [component for component in row["component_ids"] if component in components]
        if ids:
            species.append({**row, "component_ids": ids})
    if {component for row in species for component in row["component_ids"]} != components:
        raise ValueError("Bundled packet components are missing from the Data index")
    names = sorted({ref.split("/")[0] for ref in packets})
    return {"packets": {name: index["packets"][name] for name in names}, "species": species}


def validate_selected(data, packets):
    for ref, entry in packets.items():
        root = data / "packets" / ref
        errors = validator.validate_packet(root / "packet.toml")
        if errors:
            raise ValueError("\n".join(errors))
        with (root / "packet.toml").open("rb") as stream:
            manifest = tomllib.load(stream)
        basis = manifest["license_or_use_basis"]
        source_terms = " ".join(source["use_basis"] for source in manifest["sources"])
        pattern, _ = LICENSE_TERMS[entry["license"]]
        if not re.search(pattern, basis, re.I) or re.search(r"BY[- ]NC", f"{basis} {source_terms}", re.I):
            raise ValueError(f"Bundled packet {ref} has inconsistent redistribution terms")
        actual = validator.packet_fingerprint(root)
        if actual != entry["packet_fingerprint"]:
            raise ValueError(f"Bundled packet {ref} fingerprint {actual} differs from the allowlist")
    for notice in notice_paths(packets):
        if not (data / "packets" / notice).read_bytes().strip():
            raise ValueError(f"Invalid bundled notice: {notice}")


def verify_staged(data, *, archive_root=None):
    document, packets, metadata_sha256 = allowlist()
    validate_selected(data, packets)
    expected = {"bundled-packets.json", "packet-index.json", "packet-locks.json", "packets"}
    if data.is_symlink() or {path.name for path in data.iterdir()} != expected:
        raise ValueError(f"Unexpected staged packet metadata or content under {data}")
    root = data / "packets"
    names = {ref.split("/")[0] for ref in packets}
    actual = {path.relative_to(root).as_posix() for path in root.glob("*/*")}
    if {path.name for path in root.iterdir()} != names or actual != packets.keys():
        raise ValueError(f"Unexpected staged packet inventory under {root}: {sorted(actual)}")
    if (data / "bundled-packets.json").is_symlink() or read_json(data / "bundled-packets.json") != document:
        raise ValueError("Staged allowlist differs from the release allowlist")
    has_repo_data = (DATA / "packet-index.json").is_file() and (DATA / "packet-locks.json").is_file()
    for filename, filtered in (("packet-index.json", selected_index), ("packet-locks.json", selected_locks)):
        path = data / filename
        if path.is_symlink():
            raise ValueError(f"Unexpected symlinked staged metadata: {path}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != metadata_sha256[filename]:
            raise ValueError(
                f"Staged metadata {path} digest {digest} differs from allowlist {metadata_sha256[filename]}"
            )
        if has_repo_data and read_json(path) != filtered(DATA, packets):
            raise ValueError(f"Staged metadata {path} differs from repository Data source")
    if archive_root is not None:
        archive_base = archive_root.resolve()
        data_rel = data.resolve().relative_to(archive_base)
        expected_manifests = {(data_rel / "packets" / ref / "packet.toml").as_posix() for ref in packets}
        found_paths = list(archive_base.rglob("packet.toml"))
        symlink_manifests = sorted(
            path.relative_to(archive_base).as_posix() for path in found_paths if path.is_symlink()
        )
        if symlink_manifests:
            raise ValueError(f"Symlinked packet manifests under {archive_root}: {symlink_manifests}")
        found_manifests = {path.relative_to(archive_base).as_posix() for path in found_paths}
        if found_manifests != expected_manifests:
            stray = sorted(found_manifests - expected_manifests)
            missing = sorted(expected_manifests - found_manifests)
            raise ValueError(
                f"Archive packet manifests mismatch under {archive_root}: unexpected={stray}, missing={missing}"
            )
    for ref, entry in packets.items():
        print(f"bundled packet {ref} sha256:{entry['packet_fingerprint']} ({entry['license']})")


def stage(destination):
    packets = selection()
    bundled = ENGINE / "data" / "bundled"
    source = bundled if bundled.is_dir() else DATA
    if source == bundled:
        verify_staged(source)
    else:
        validate_selected(source, packets)
    locks = selected_locks(source, packets)
    index = selected_index(source, packets)

    if source.resolve().is_relative_to(destination.resolve()) or destination.resolve().is_relative_to(source.resolve()):
        raise ValueError(f"Staging directory overlaps packet source: {destination}")
    if destination.exists():
        if any(destination.iterdir()) and not (destination / ALLOWLIST.name).is_file():
            raise ValueError(f"Refusing to replace a directory without a bundled packet manifest: {destination}")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    shutil.copyfile(ALLOWLIST, destination / ALLOWLIST.name)
    for name, value in (("packet-index.json", index), ("packet-locks.json", locks)):
        (destination / name).write_bytes((json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode())
    for ref in packets:
        shutil.copytree(source / "packets" / ref, destination / "packets" / ref)
    return source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    build = commands.add_parser("stage")
    build.add_argument("destination", type=Path)
    build.add_argument("--depfile", type=Path)
    build.add_argument("--stamp", type=Path)
    commands.add_parser("dist")
    verify = commands.add_parser("verify")
    verify.add_argument("data", type=Path)
    verify.add_argument("--licenses", type=Path)
    verify.add_argument("--archive-root", type=Path)
    args = parser.parse_args()
    if args.mode == "dist":
        dist = Path(os.environ["MESON_PROJECT_DIST_ROOT"])
        bundled = dist / "data" / "bundled"
        stage(bundled)
        validator_path = shutil.copyfile(VALIDATOR, dist / "tools" / VALIDATOR.name)
        tests_root = dist / "tests"
        if tests_root.is_dir():
            for manifest in sorted(tests_root.rglob("packet.toml")):
                shutil.rmtree(manifest.parent)
                parent = manifest.parent.parent
                while parent != tests_root and parent.is_dir() and not any(parent.iterdir()):
                    parent.rmdir()
                    parent = parent.parent
        verify_staged(bundled, archive_root=dist)
        # meson-python preserves file mtimes, including additions made after git archive.
        if "SOURCE_DATE_EPOCH" in os.environ:
            epoch = int(os.environ["SOURCE_DATE_EPOCH"])
            for path in (validator_path, bundled, *bundled.rglob("*")):
                os.utime(path, (epoch, epoch), follow_symlinks=False)
    elif args.mode == "stage":
        source = stage(args.destination)
        if args.depfile:
            def escape(path):
                return path.as_posix().replace(" ", "\\ ").replace(":", "\\:").replace("#", "\\#").replace("$", "$$")

            dependencies = [ALLOWLIST, VALIDATOR, source / "packet-index.json", source / "packet-locks.json"]
            for ref in selection():
                packet = source / "packets" / ref
                files = (item for item in packet.rglob("*") if item.is_file())
                dependencies.extend(sorted(files, key=lambda item: item.relative_to(packet).parts))
            args.depfile.write_text(
                f"{args.stamp.name}: {' '.join(map(escape, dependencies))}\n", encoding="utf-8",
            )
            args.stamp.write_text("Bundled packets verified\n", encoding="utf-8")
    else:
        verify_staged(args.data, archive_root=args.archive_root)
        if args.licenses:
            for notice in notice_paths(selection()):
                destination = args.licenses / notice
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(args.data / "packets" / notice, destination)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as error:
        raise SystemExit(str(error)) from error
