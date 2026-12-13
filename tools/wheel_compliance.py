"""Public Linux wheel inventory shared by the collector and the installation check."""
import base64
import csv
import hashlib
import json
import re
import tomllib
from email.parser import BytesParser
from io import BytesIO
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from elftools.elf.dynamic import DynamicSection
from elftools.elf.elffile import ELFFile

SHARED = {"libblas3": "libblas", "liblapack3": "liblapack", "libgfortran5": "libgfortran"}
STATIC = {
    "NOTICE", "Ipopt", "MUMPS", "CeCILL-C_V1-en.txt", "CeCILL-C_V1-fr.txt", "PORD",
    "MUMPS-AMD", "MUMPS-LAPACK", "HiGHS", "pdqsort", "filereaderlp", "CppAD", "CppAD-EPL",
    "Eigen", "Eigen-MPL-2.0", "Ceres", "nanobind", "robin-map", "NIST", "ASL-funcadd", "ASL-stdio1",
}
FORBIDDEN = re.compile("hsl|ma27|ma57|cholmod|spqr|suitesparse|scotch|esmumps|gomp|glog|gflags|unwind|bz2|lzma", re.IGNORECASE)


def check_inventory(archive: ZipFile) -> str:
    names = archive.namelist()
    (sbom,) = (n for n in names if n.endswith(".dist-info/sboms/auditwheel.cdx.json"))
    info = sbom.split("/")[0]
    components = json.loads(archive.read(sbom))["components"]
    if sorted(c["name"] for c in components) != sorted(["epcsaft", *SHARED]):
        raise ValueError(f"unexpected SBOM components: {components}")
    bundled = [PurePosixPath(n).name for n in names if n.startswith("epcsaft.libs/") and not n.endswith("/")]
    for stem in SHARED.values():
        if sum(bool(re.fullmatch(stem + r"-[0-9a-f]+\.so\.\d+(\.\d+)*", n)) for n in bundled) != 1:
            raise ValueError(f"expected one bundled {stem} in {bundled}")
    if len(bundled) != len(SHARED):
        raise ValueError(f"unexpected bundled libraries: {bundled}")
    for name in names:
        if FORBIDDEN.search(name):
            raise ValueError(f"forbidden wheel member: {name}")
        with archive.open(name) as stream:
            if stream.read(4) != b"\x7fELF":
                continue
            elf = ELFFile(BytesIO(b"\x7fELF" + stream.read()))
        dynamic = elf.get_section_by_name(".dynamic")
        if not isinstance(dynamic, DynamicSection):
            raise TypeError(f"missing dynamic section in {name}")
        for tag in dynamic.iter_tags("DT_NEEDED"):
            needed = tag.needed  # type: ignore[attr-defined]  # pyelftools sets this for DT_NEEDED
            if FORBIDDEN.search(needed):
                raise ValueError(f"{name} requires {needed}")
    return info


def verify_licenses(archive: ZipFile) -> None:
    info = check_inventory(archive)
    root = Path(__file__).resolve().parents[1]
    metadata = BytesParser().parsebytes(archive.read(f"{info}/METADATA"))
    project = tomllib.loads((root / "engine/pyproject.toml").read_text())["project"]
    if metadata.get_all("License-Expression") != [project["license"]]:
        raise ValueError("wheel license expression differs from engine/pyproject.toml")
    for name in ("LICENSE", "NOTICE"):
        if archive.read(f"{info}/licenses/{name}") != (root / name).read_bytes():
            raise ValueError(f"wheel {name} differs from repository copy")
    headers = metadata.get_all("License-File", [])
    expected = {f"third-party/{name}" for name in STATIC | SHARED.keys()} | {"LICENSE", "NOTICE"}
    if missing := expected.difference(headers):
        raise ValueError(f"missing License-File headers: {sorted(missing)}")
    record = {p: (digest, size) for p, digest, size in csv.reader(
        archive.read(f"{info}/RECORD").decode().splitlines()
    )}
    for name in headers:
        path = f"{info}/licenses/{name}"
        content = archive.read(path)
        digest = base64.urlsafe_b64encode(hashlib.sha256(content).digest()).rstrip(b"=").decode()
        if record.get(path) != ("sha256=" + digest, str(len(content))):
            raise ValueError(f"incorrect RECORD entry for {path}")
        if not content.strip():
            raise ValueError(f"empty license: {name}")
