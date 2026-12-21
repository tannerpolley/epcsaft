"""Add the release inventory and packet notices, regenerate RECORD and verify all members."""
import argparse
import csv
import json
import os
import re
import time
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from wheel_compliance import (
    identity,
    notice_paths,
    record_hash,
    selection,
    verify_licenses,
)


def release_sbom(data: bytes, commit: str) -> bytes:
    """Give local CycloneDX component IDs and dependency references stable source URLs."""
    source = f"https://github.com/tannerpolley/epcsaft/tree/{commit}/engine/rust/crates/"
    normalized = re.sub(r'path\+file://[^"]+/engine/rust/crates/', source, data.decode())
    report = json.loads(normalized)
    epoch = int(os.environ["SOURCE_DATE_EPOCH"])
    report["metadata"]["timestamp"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(epoch))
    return json.dumps(report, sort_keys=True).encode()


def collect(wheel: Path, *, inventory: Path) -> None:
    with TemporaryDirectory(dir=wheel.parent) as tmp:
        with ZipFile(wheel) as source:
            target = identity(source)
            info = f"epcsaft-{target['version']}.dist-info"
            licenses = {}
            for notice in notice_paths(selection()):
                relative = notice.as_posix()
                licenses[f"bundled-packets/{relative}"] = source.read(f"epcsaft/data/packets/{relative}")
            metadata = f"{info}/METADATA"
            record = f"{info}/RECORD"
            headers, body = source.read(metadata).replace(b"\r\n", b"\n").split(b"\n\n", 1)
            additions = {f"{info}/licenses/third-party/{name}": data for name, data in licenses.items()}
            provenance = json.loads(inventory.read_bytes())
            additions[f"{info}/epcsaft-native.json"] = json.dumps(provenance, sort_keys=True).encode()
            sbom = f"{info}/sboms/epcsaft-py.cyclonedx.json"
            additions[sbom] = release_sbom(source.read(sbom), provenance["commit"])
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
    parser.add_argument("--inventory", type=Path, required=True)
    args = parser.parse_args()
    collect(args.wheel, inventory=args.inventory)
