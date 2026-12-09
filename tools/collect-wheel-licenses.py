"""Complete the repaired wheel's PEP 639 inventory and regenerate RECORD."""
import base64
import csv
import hashlib
import os
import sys
import time
from importlib.metadata import distribution
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from wheel_compliance import SHARED, check_inventory, verify_licenses

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine" / "tools"))
from stage_bundled_packets import notice_paths, selection


def collect(wheel: Path, ceres: Path, mumps: Path, ipopt: Path, highs: Path) -> None:
    engine = Path(__file__).resolve().parents[1] / "engine"
    (cppad,) = (engine / "build/subprojects").glob("CppAD-*/COPYING")
    asl = engine / "build/subprojects/packagefiles/asl"
    mumps /= "share/licenses/mumps"
    nb = distribution("nanobind")
    (license_file,) = [p for p in nb.files or [] if str(p).endswith(".dist-info/licenses/LICENSE")]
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
    with TemporaryDirectory(dir=wheel.parent) as tmp, ZipFile(wheel) as source:
        info = check_inventory(source)
        for notice in notice_paths(selection()):
            relative = notice.as_posix()
            licenses[f"bundled-packets/{relative}"] = source.read(f"epcsaft/data/packets/{relative}")
        metadata = f"{info}/METADATA"
        record = f"{info}/RECORD"
        headers, body = source.read(metadata).split(b"\n\n", 1)
        additions = {f"{info}/licenses/third-party/{name}": data for name, data in licenses.items()}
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
                digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
                writer.writerow([name, "sha256=" + digest, len(data)])
            writer.writerow([record, "", ""])
            dest.writestr(ZipInfo(record, stamp), rows.getvalue(), ZIP_DEFLATED)
        with ZipFile(output) as finished:
            verify_licenses(finished)
        output.replace(wheel)


if __name__ == "__main__":
    collect(*map(Path, sys.argv[1:]))
