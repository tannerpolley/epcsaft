"""Bind both audited Rust images to the release archive and locked crate sources."""
import argparse
import hashlib
import json
import tarfile
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wheel_compliance import checkout_inputs, identity, rust_inputs
from wheel_native import engine_members, native_inventory, rust_wheel


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stage(wheel: Path, archive: Path, commit: str, toolchain: str) -> None:
    with ZipFile(wheel) as repaired:
        target = identity(repaired)
        if not rust_wheel(repaired):
            raise ValueError("legacy wheel in Rust release")
        members = native_inventory(repaired, target["platform"], target["abi"])
        engine_members(list(members), target["platform"], target["abi"], rust=True)
    prefix = f"epcsaft-{target['version']}"
    if archive.name != prefix + ".tar.gz":
        raise ValueError("candidate filename differs from wheel")
    with tarfile.open(archive, "r:gz") as candidate:
        def read(rel):
            stream = candidate.extractfile(f"{prefix}/engine/{rel}")
            if stream is None:
                raise ValueError(f"missing archive input: {rel}")
            return stream.read()

        if candidate.pax_headers.get("comment") != commit or read("VERSION.txt").decode().strip() != target["version"]:
            raise ValueError("candidate version or commit differs from wheel")
        rust = rust_inputs(read("rust/Cargo.lock"), read("rust-toolchain.toml"))
        if rust != checkout_inputs():
            raise ValueError("candidate Cargo lock or toolchain differs from checkout")
    source = {"origin": f"epcsaft {commit}", "license": "LICENSE", "source": archive.name, "source_sha256": sha256(archive)}
    rows = {name: dict(source, sha256=member["sha256"]) for name, member in members.items()}
    with TemporaryDirectory() as tmp:
        inventory = Path(tmp) / "inventory.json"
        inventory.write_text(json.dumps({"commit": commit, "toolchain": toolchain, "rust": rust, "members": rows}), encoding="utf-8")
        import_module("collect-wheel-licenses").collect(wheel, inventory=inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--toolchain", required=True)
    stage(**vars(parser.parse_args()))
