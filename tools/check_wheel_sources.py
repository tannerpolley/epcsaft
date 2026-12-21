"""Match repaired wheel identities and corresponding sources to a release source set."""
import argparse
import hashlib
import io
import json
import re
import tarfile
from email.parser import Parser
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from wheel_compliance import (
    ABIS,
    HISTORICAL,
    PLATFORMS,
    historical_components,
    identity,
    rust_inputs,
    verify_licenses,
)

SOURCE_PACKAGE = {"libblas3": "lapack", "liblapack3": "lapack", "libgfortran5": "gcc-14"}


def inventory(wheels: list[Path], *, complete: bool = False, historical: bool = False) -> dict:
    """Key released artifacts independently of input order and macOS deployment floor."""
    if not wheels:
        raise ValueError("expected at least one release wheel")
    records = {}
    for wheel in wheels:
        with ZipFile(wheel) as archive:
            target = identity(archive)
            if (target["platform"] == HISTORICAL) != historical:
                raise ValueError("historical artifacts require explicit, separate verification")
            if historical:
                components = historical_components(archive)
                target["ubuntu"] = sorted({(SOURCE_PACKAGE[c["name"]], c["version"])
                                           for c in components if c["name"] != "epcsaft"})
            else:
                target, _ = verify_licenses(archive)
        key = "{version}/{abi}/{platform}".format(**target)
        if key in records:
            raise ValueError(f"duplicate wheel target: {key}")
        with wheel.open("rb") as stream:
            target["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
        records[key] = target
    if len({(r["version"], r.get("commit")) for r in records.values()}) != 1:
        raise ValueError("mixed wheel versions or source commits")
    if complete:
        required = {f"{target['version']}/{abi}/{platform}" for abi in ABIS for platform in PLATFORMS}
        if records.keys() != required:
            raise ValueError(f"incomplete wheel matrix, missing {sorted(required - records.keys())}")
    return records


def ubuntu_sources(records: dict) -> set[tuple[str, str]]:
    return {pair for target in records.values() for pair in target.get("ubuntu", [])}


def source_hashes(records: dict) -> dict[str, str]:
    hashes = {}
    for target in records.values():
        for name, digest in target.get("rust", {}).get("crates", {}).items():
            if hashes.setdefault(name, digest) != digest:
                raise ValueError(f"conflicting SHA-256 for {name}")
        for row in target.get("members", {}).values():
            name, digest = row["source"], row["source_sha256"]
            if hashes.setdefault(name, digest) != digest:
                raise ValueError(f"conflicting SHA-256 for {name}")
    return hashes


def verify(source_set: Path, wheels: list[Path], *, complete: bool = False, historical: bool = False) -> dict:
    records = inventory(wheels, complete=complete, historical=historical)
    sources = ubuntu_sources(records)
    with tarfile.open(source_set, "r:gz") as archive:
        files = {}
        hashes = {}
        stored = None
        for member in archive:
            path = PurePosixPath(member.name)
            if path in files or ".." in path.parts or path.is_absolute() or not (member.isfile() or member.isdir()):
                raise ValueError(f"invalid source member: {path}")
            if not member.isfile():
                continue
            if not sources and path.parts[0] != "source-set":
                raise ValueError(f"invalid source member: {path}")
            files[path] = member
            stream = archive.extractfile(member)
            assert stream is not None
            name = member.name.removeprefix("source-set/")
            if name == "SHA256SUMS":
                stored = stream.read()
            else:
                hashes[path] = hashlib.file_digest(stream, "sha256").hexdigest()
        if not sources:
            for name, digest in source_hashes(records).items():
                path = PurePosixPath("source-set") / name
                if path not in hashes:
                    raise ValueError(f"missing corresponding source: {name}")
                if hashes[path] != digest:
                    raise ValueError(f"incorrect SHA-256 for {name}")
            target = next(iter(records.values()))
            prefix = f"epcsaft-{target['version']}"
            candidate = archive.extractfile(f"source-set/{prefix}.tar.gz")
            with tarfile.open(fileobj=io.BytesIO(candidate.read()), mode="r:gz") as source:
                lock = source.extractfile(f"{prefix}/engine/rust/Cargo.lock").read()
                toolchain = source.extractfile(f"{prefix}/engine/rust-toolchain.toml").read()
                if (source.pax_headers.get("comment") != target["commit"]
                        or rust_inputs(lock, toolchain) != target["rust"]):
                    raise ValueError("archived Cargo inputs or revision differ from wheels")
            for name, field in (("Cargo.lock", "cargo_lock_sha256"), ("rust-toolchain.toml", "toolchain_sha256")):
                if hashes.get(PurePosixPath("source-set", name)) != target["rust"][field]:
                    raise ValueError(f"source-set {name} differs from the archive")
            if {str(p.relative_to("source-set")) for p in hashes if p.suffix == ".crate"} != set(target["rust"]["crates"]):
                raise ValueError("archived crate inventory differs from Cargo.lock")
            revision = archive.extractfile("source-set/candidate-revision.txt")
            if revision.read().decode().strip() != next(iter(records.values()))["commit"]:
                raise ValueError("wheel commit differs from candidate revision")
            if json.load(archive.extractfile("source-set/wheels.json")) != records:
                raise ValueError("wheel inventory differs from source set")
        if stored is not None or not sources:
            actual = "".join(f"{digest}  {path.as_posix().removeprefix('source-set/')}\n"
                             for path, digest in hashes.items())
            if stored != actual.encode():
                raise ValueError("inner SHA256SUMS differs from packed files")
        for source, version in sorted(sources):
            filename = f"{source}_{version.split(':')[-1]}.dsc"
            matches = [p for p in files if p.name == filename]
            if len(matches) != 1:
                raise ValueError(f"expected one {filename} in {source_set.name}, found {len(matches)}")
            path = matches[0]
            stream = archive.extractfile(files[path])
            assert stream is not None  # regular file
            # Signed Debian descriptors place their control fields after the PGP preamble.
            fields = re.search(r"^Format: .*", stream.read().decode(), re.MULTILINE | re.DOTALL)
            if fields is None:
                raise ValueError(f"missing control fields in {filename}")
            descriptor = Parser().parsestr(fields.group())
            if descriptor["Source"] != source or descriptor["Version"] != version:
                raise ValueError(f"{filename}: source name or version differs from the wheel")
            checksums = descriptor.get("Checksums-Sha256", "").strip().splitlines()
            names = [row.split()[-1] for row in checksums]
            deb_version = version.split(":")[-1]
            upstream = deb_version.rsplit("-", 1)[0]
            for prefix in (f"{source}_{upstream}.orig.tar.", f"{source}_{deb_version}.debian.tar."):
                if not any(name.startswith(prefix) for name in names):
                    raise ValueError(f"{filename}: missing checksum for {prefix}*")
            for row in checksums:
                digest, size, name = row.split()
                member = files.get(path.parent / name)
                if name != PurePosixPath(name).name or member is None or member.size != int(size):
                    raise ValueError(f"{filename}: missing or incorrect size for {name}")
                if hashes[path.parent / name] != digest:
                    raise ValueError(f"{filename}: incorrect SHA-256 for {name}")
            print(f"Verified {filename} and {len(checksums)} source files")

    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_set", type=Path)
    parser.add_argument("wheels", type=Path, nargs="+")
    parser.add_argument("--historical", action="store_true", help="verify archived Ubuntu artifacts only")
    parser.add_argument("--complete", action="store_true", help="require all 15 public targets")
    parser.add_argument("--manifest", type=Path, help="write verified records keyed by version/ABI/platform")
    args = parser.parse_args()
    records = verify(args.source_set, args.wheels, complete=args.complete, historical=args.historical)
    if args.manifest:
        args.manifest.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
