"""Fail closed unless the active interpreter uses the declared unified Engine wheel.

Historical wheels can be checked explicitly for installed byte identity. Current wheels
require the Rust binary audit and authenticated installation provenance."""

from __future__ import annotations

import argparse
import csv
import ctypes
import json
import re
from importlib import import_module, metadata
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import url2pathname
from zipfile import ZipFile

from wheel_compliance import (
    HISTORICAL,
    identity,
    record_hash,
    verify_licenses,
    verify_record,
)
from wheel_native import engine_members, native_image, native_inventory, rust_wheel

engine_identity = import_module("engine_identity")

PUBLIC_MODULES = ("epcsaft", "epcsaft.equilibrium")
NATIVE_ENTRYPOINTS = (
    "build_parameters",
    "HelmholtzModel",
    "infinite_dilution_reference",
    "electrolyte_activity",
    "compile_problem",
    "sensitivity",
    "solve_equilibrium",
)
NATIVE_MEMBER_PREFIX = "epcsaft/_core."
ASL_MEMBER = "epcsaft/libepcsaft_asl.so"
NATIVE_MEMBER = "epcsaft/libepcsaft_native.so"
SPARSE_LOCK_MEMBER = "epcsaft/libepcsaft_ipopt_lock.so"
TRANSIENT_WHEEL_RUNPATH = b"/wheel/platlib/lib"


def normalized_distribution_name(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def unexpected_native(root: Path, name: str) -> bool:
    if native_image(name, b""):
        return True
    path = root / name
    if path.is_file() and path.resolve().is_relative_to(root):
        with path.open("rb") as stream:
            return native_image(name, stream.read(4))
    return False


def verify(wheel: Path, *, public: bool = True) -> None:
    wheel = wheel.resolve()
    if wheel.suffix != ".whl" or not wheel.is_file():
        raise SystemExit(f"Engine wheel does not exist: {wheel}")

    key = engine_identity._file_key(wheel)
    with ZipFile(wheel) as archive:
        rust = public
        if public and not rust_wheel(archive):
            raise ValueError("expected Rust Engine wheel")
        if rust:
            target = identity(archive)
            if target["platform"].startswith("manylinux") and not target["platform"].startswith("manylinux_2_28_"):
                raise ValueError("expected manylinux_2_28 distribution wheel")
            if any(name.endswith(".dist-info/epcsaft-native.json") for name in archive.namelist()):
                target, record = verify_licenses(archive)
                native = target["members"]
            else:
                native_data = {}
                record = verify_record(archive, native_data=native_data)
                native = native_inventory(archive, target["platform"], target["abi"], native_data=native_data)
                del native_data
            members = engine_members(list(native), target["platform"], target["abi"], rust=True)
            asl = members["asl"]
        else:
            if identity(archive)["platform"] != HISTORICAL:
                raise ValueError("legacy verification requires an archived wheel")
            record = verify_record(archive)
            matches = {n for n in record if n.startswith("epcsaft/") and n.endswith(".so")}
            extensions = {n for n in matches if n.startswith(NATIVE_MEMBER_PREFIX)}
            libraries = matches - extensions
            if len(extensions) != 1 or ASL_MEMBER not in libraries or libraries - {
                ASL_MEMBER, NATIVE_MEMBER, SPARSE_LOCK_MEMBER
            }:
                raise SystemExit(f"unexpected historical Engine native members: {matches}")
            for member in matches:
                if TRANSIENT_WHEEL_RUNPATH in archive.read(member):
                    raise SystemExit(f"transient build runpath embedded in {member}")
            asl = ASL_MEMBER

    epcsaft_distributions = [
        distribution
        for distribution in metadata.distributions()
        if (name := normalized_distribution_name(distribution.metadata.get("Name", ""))).startswith("epcsaft")
        and name != "epcsaft-pse"
    ]
    names = [distribution.metadata.get("Name", "") for distribution in epcsaft_distributions]
    if names != ["epcsaft"]:
        raise SystemExit(f"expected one unified epcsaft Engine, found {names}")

    distribution = epcsaft_distributions[0]
    direct_url = json.loads(distribution.read_text("direct_url.json") or "{}")
    if direct_url.get("dir_info", {}).get("editable", False):
        raise SystemExit("editable Engine install is forbidden")
    installed_from = Path(url2pathname(urlparse(direct_url.get("url", "")).path)).resolve()
    if installed_from != wheel:
        raise SystemExit(f"unexpected Engine install source: {installed_from}")

    if rust:
        sha256 = engine_identity.digest(wheel)
        if (urlparse(direct_url["url"]).scheme != "file" or
                direct_url.get("archive_info", {}).get("hashes", {}).get("sha256") != sha256):
            raise SystemExit("Rust wheel does not match direct_url SHA256")
        if engine_identity._file_key(wheel) != key:
            raise SystemExit("Rust wheel changed during verification")

    installed_root = Path(str(distribution.locate_file(""))).resolve()
    # Installers add rows (direct_url.json, pyc, etc.). Every original row must survive.
    rows = csv.reader((distribution.read_text("RECORD") or "").splitlines())
    installed_rows = {}
    for path, digest, size in rows:
        if path in installed_rows:
            raise SystemExit(f"duplicate installed RECORD entry for {path}")
        if rust and path not in record and unexpected_native(installed_root, path):
            raise SystemExit(f"unexpected native installed RECORD entry: {path}")
        installed_rows[path] = (digest, size)
    for path, digest in record.items():
        installed = installed_root / path
        if not installed.is_file() or installed_root not in installed.resolve().parents:
            raise SystemExit(f"{installed} is missing; wheel RECORD lists {path}")
        if installed_rows.get(path) != (digest, str(installed.stat().st_size)):
            raise SystemExit(f"installed RECORD or size differs from {wheel.name} RECORD for {path}")
        actual = record_hash(installed.read_bytes())
        if actual != digest:
            raise SystemExit(f"{installed} differs from {wheel.name} RECORD: {actual}, expected {digest}")
    extra = sorted(
        str(path.relative_to(installed_root))
        for directory in ("epcsaft", "epcsaft.libs")
        for path in (installed_root / directory).rglob("*")
        if path.is_file()
        and path.relative_to(installed_root).as_posix() not in record
        and ("__pycache__" not in path.parts or (rust and unexpected_native(installed_root, str(path))))
    )
    if extra:
        raise SystemExit(f"installed epcsaft files absent from {wheel.name} RECORD: {extra}")
    installed_asl = Path(str(distribution.locate_file(asl))).resolve()
    if not installed_asl.is_file() or installed_root not in installed_asl.parents:
        raise SystemExit(f"ASL library is outside the installed wheel: {installed_asl}")
    if rust and any((installed_root / name).resolve() != installed_root / name for name in native):
        raise SystemExit("redirected Rust native image")
    if rust:
        before_import = set(engine_identity.loaded_images())
    origins = []
    for name in (*PUBLIC_MODULES, "epcsaft._core"):
        module = import_module(name)
        if module.__file__ is None:
            raise SystemExit(f"missing module origin for {name}")
        origin = Path(module.__file__).resolve()
        if installed_root not in origin.parents or origin.relative_to(installed_root).as_posix() not in record:
            raise SystemExit(f"{name} is outside the installed wheel: {origin}")
        origins.append(f"{name}={origin.relative_to(installed_root)}")
    core = import_module("epcsaft._core")
    if rust and engine_identity._backend(core, distribution) != "rust":
        raise SystemExit("installed Engine backend differs from wheel")
    if rust:
        # Hold the adapter open through the module snapshot, including on Windows.
        adapter = ctypes.CDLL(str(installed_asl))
        loaded = engine_identity.loaded_identity(_verified_wheel=(wheel, key, sha256, record))
        expected = {installed_root / name for name in native}
        images = set(engine_identity.loaded_images())
        audit = import_module("audit_wheel")
        basenames = {item.name.lower() for item in expected}
        unexpected = {
            path for path in images - expected
            if path.name.lower() in basenames or "epcsaft" in path.name.lower()
            or path.parent.name.lower() in {"epcsaft", "epcsaft.libs"}
            or path.is_relative_to(installed_root / "epcsaft")
            or (path not in before_import and audit.FORBIDDEN.search(path.name))
        }
        if (loaded["backend"] != "rust" or loaded["wheel"] != str(wheel)
                or loaded["extension"] != str(installed_root / members["core"])
                or loaded["asl_library"] != str(installed_asl)
                or not expected <= images or unexpected):
            raise SystemExit(f"Rust loaded images differ from wheel: {unexpected}, missing {expected - images}")
        del adapter
    missing = [name for name in NATIVE_ENTRYPOINTS if not callable(getattr(core, name, None))]
    if missing:
        raise SystemExit(f"current Engine extension lacks {missing}")

    print(f"epcsaft {distribution.version} installed from {wheel}; {len(record)} RECORD hashes match")
    print("module origins: " + ", ".join(origins))
    if public:
        import_module("check-installed-packets").check_installed()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--legacy", action="store_true", help="check a historical installation without public release qualification")
    arguments = parser.parse_args()
    verify(arguments.wheel, public=not arguments.legacy)


if __name__ == "__main__":
    main()
