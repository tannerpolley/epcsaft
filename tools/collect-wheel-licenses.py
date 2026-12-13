"""Complete the repaired wheel's PEP 639 inventory and regenerate RECORD.

For each new target, set SOURCE_DATE_EPOCH and pass --inventory INPUT.json
and --licenses-dir DIR. DIR contains the STATIC notices from wheel_compliance
and the bundled library notices under their third-party-relative names.
INPUT.json has commit (full SHA), toolchain (description with versions) and
members keyed by repaired wheel path. Each member specifies origin, sha256
(repaired bytes), license (License-File value), source (archive basename)
and source_sha256. Engine members use LICENSE and epcsaft-VERSION.tar.gz.
Other sources come from build-source-set.py pins or its --download-cache.
"""
import argparse
import csv
import json
import os
import time
from importlib.metadata import distribution
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from wheel_compliance import HISTORICAL, SHARED, identity, notice_paths, record_hash, selection, verify_licenses


def ubuntu_licenses(ceres: Path, mumps: Path, ipopt: Path, highs: Path) -> dict[str, bytes]:
    engine = Path(__file__).resolve().parents[1] / "engine"
    (cppad,) = (engine / "build/subprojects").glob("CppAD-*/COPYING")
    asl = engine / "build/subprojects/packagefiles/asl"
    mumps /= "share/licenses/mumps"
    nb = distribution("nanobind")
    (license_file,) = [p for p in nb.files or [] if p.as_posix().endswith(".dist-info/licenses/LICENSE")]
    files = {
        "NOTICE": engine / "NOTICE", "Ipopt": ipopt / "share/licenses/ipopt/LICENSE",
        "MUMPS": mumps / "LICENSE", "PORD": mumps / "README",
        "MUMPS-AMD": mumps / "AMD", "MUMPS-LAPACK": mumps / "LAPACK",
        **{p.name: p for p in mumps.glob("CeCILL-C*.txt")},
        "HiGHS": highs / "LICENSE.txt", "pdqsort": highs / "extern/pdqsort/license.txt",
        "filereaderlp": highs / "highs/io/filereaderlp/LICENSE",
        "CppAD": cppad, "CppAD-EPL": cppad.with_name("epl-2.0.txt"),
        "Eigen-MPL-2.0": Path("/usr/share/common-licenses/MPL-2.0"),
        "Eigen": Path("/usr/share/doc/libeigen3-dev/copyright"),
        "Ceres": ceres / "share/licenses/ceres/LICENSE", "nanobind": Path(str(nb.locate_file(license_file))),
        "NIST": engine / "data/superancillary/LICENSE-NIST.md",
        "ASL-funcadd": asl / "funcadd.h", "ASL-stdio1": asl / "stdio1.h",
        **{pkg: Path("/usr/share/doc") / pkg / "copyright" for pkg in SHARED},
    }
    licenses = {name: path.read_bytes() for name, path in files.items()}
    robin = Path(str(nb.locate_file("nanobind/ext/robin_map/include/tsl/robin_map.h"))).read_bytes()
    licenses["robin-map"] = robin[:robin.index(b"*/") + 2] + b"\n"
    return licenses


def collect(wheel: Path, *prefixes: Path, inventory: Path | None = None, licenses_dir: Path | None = None) -> None:
    """New targets supply third-party notice files and the repaired binary provenance."""
    with TemporaryDirectory(dir=wheel.parent) as tmp:
        with ZipFile(wheel) as source:
            target = identity(source)
            info = f"epcsaft-{target['version']}.dist-info"
            if target["platform"] == HISTORICAL:
                if inventory or licenses_dir or len(prefixes) != 4:
                    raise ValueError("historical Ubuntu wheels require four native prefixes")
                licenses = ubuntu_licenses(*prefixes)
            else:
                if prefixes or inventory is None or licenses_dir is None:
                    raise ValueError("provide --inventory and --licenses-dir for repaired wheels")
                licenses = {p.relative_to(licenses_dir).as_posix(): p.read_bytes()
                            for p in licenses_dir.rglob("*") if p.is_file()}
            for notice in notice_paths(selection()):
                relative = notice.as_posix()
                licenses[f"bundled-packets/{relative}"] = source.read(f"epcsaft/data/packets/{relative}")
            metadata = f"{info}/METADATA"
            record = f"{info}/RECORD"
            headers, body = source.read(metadata).replace(b"\r\n", b"\n").split(b"\n\n", 1)
            additions = {f"{info}/licenses/third-party/{name}": data for name, data in licenses.items()}
            if inventory:
                additions[f"{info}/epcsaft-native.json"] = json.dumps(json.loads(inventory.read_bytes()), sort_keys=True).encode()
            additions[metadata] = b"\n".join([headers, *(f"License-File: third-party/{n}".encode()
                                                           for n in sorted(licenses))]) + b"\n\n" + body
            output = Path(tmp) / wheel.name
            stamp = time.gmtime(max(315532800, int(os.environ["SOURCE_DATE_EPOCH"])))[:6]
            rows = StringIO(newline="")
            writer = csv.writer(rows, lineterminator="\n")
            with ZipFile(output, "w") as dest:
                for name in sorted(set(source.namelist()) | additions.keys()):
                    if name == record or name.endswith("/"):
                        continue
                    data = additions[name] if name in additions else source.read(name)
                    entry = ZipInfo(name, stamp)
                    entry.external_attr = (source.getinfo(name).external_attr if name in source.NameToInfo
                                           else 0o100644 << 16)
                    dest.writestr(entry, data, ZIP_DEFLATED)
                    writer.writerow([name, record_hash(data), len(data)])
                writer.writerow([record, "", ""])
                dest.writestr(ZipInfo(record, stamp), rows.getvalue(), ZIP_DEFLATED)
        with ZipFile(output) as finished:
            verify_licenses(finished)
        output.replace(wheel)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    parser.add_argument("prefixes", type=Path, nargs="*", help="historical Ubuntu Ceres, MUMPS, Ipopt and HiGHS prefixes")
    parser.add_argument("--inventory", type=Path, help="JSON with commit, toolchain and members keyed by repaired path")
    parser.add_argument("--licenses-dir", type=Path, help="files relative to licenses/third-party/")
    args = parser.parse_args()
    collect(args.wheel, *args.prefixes, inventory=args.inventory, licenses_dir=args.licenses_dir)
