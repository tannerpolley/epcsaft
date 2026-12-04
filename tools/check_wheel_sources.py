"""Match every release wheel's bundled Debian packages to the attached source set."""
import argparse
import hashlib
import json
import re
import tarfile
from email.parser import Parser
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

SOURCE_PACKAGE = {"libblas3": "lapack", "liblapack3": "lapack", "libgfortran5": "gcc-14"}


def wheel_sources(wheel: Path) -> set[tuple[str, str]]:
    with ZipFile(wheel) as archive:
        (sbom,) = (n for n in archive.namelist() if n.endswith(".dist-info/sboms/auditwheel.cdx.json"))
        components = json.loads(archive.read(sbom))["components"]
    if sorted(c["name"] for c in components) != sorted(["epcsaft", *SOURCE_PACKAGE]):
        raise ValueError(f"{wheel.name}: unexpected auditwheel components")
    return {(SOURCE_PACKAGE[c["name"]], c["version"]) for c in components if c["name"] != "epcsaft"}


def verify(source_set: Path, wheels: list[Path]) -> None:
    if not wheels:
        raise ValueError("expected at least one release wheel")
    sources = {source for wheel in wheels for source in wheel_sources(wheel)}
    with tarfile.open(source_set, "r:gz") as archive:
        files = {PurePosixPath(m.name): m for m in archive.getmembers() if m.isfile()}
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
                stream = archive.extractfile(member)
                assert stream is not None
                actual = hashlib.sha256()
                while chunk := stream.read(1024 * 1024):
                    actual.update(chunk)
                if actual.hexdigest() != digest:
                    raise ValueError(f"{filename}: incorrect SHA-256 for {name}")
            print(f"Verified {filename} and {len(checksums)} source files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_set", type=Path)
    parser.add_argument("wheels", type=Path, nargs="+")
    args = parser.parse_args()
    verify(args.source_set, args.wheels)
