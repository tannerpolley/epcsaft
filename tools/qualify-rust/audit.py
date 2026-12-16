"""Inspect a candidate wheel or individual Engine image without loading it.

Run on the target OS. Only system dependencies are allowed beyond the two
Engine images, so a wheel cannot hide a solver behind a bundled intermediary.
"""
import argparse
import platform as host
import re
import shutil
import subprocess
import sys
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
wheel_native = import_module("wheel_native")

FORBIDDEN = re.compile(
    r"epcsaft_(native|ipopt_lock)|ipopt|mumps|ceres|highs|gfortran|quadmath|ifcore|"
    r"libfortran|blas|lapack|accelerate\.framework|libstdc\+\+|libc\+\+|msvcp|libgomp",
    re.IGNORECASE,
)
PYTHON = re.compile(r"\b_*Py[A-Z_]|python\d*\.(?:dll|so|dylib)|Python\.framework")


def run(*command: str) -> str:
    return subprocess.check_output(command, text=True, errors="replace")


def windows_tables(path: str) -> tuple[list[str], list[str], str]:
    if shutil.which("dumpbin"):
        imports = run("dumpbin", "/nologo", "/imports", path)
        exports = run("dumpbin", "/nologo", "/exports", path)
        deps = re.findall(r"(?im)^\s*(\S+\.dll)\s*$", imports)
        names = re.findall(r"(?im)^\s*\d+\s+[\da-f]+\s+[\da-f]+\s+(\S+)", exports)
    else:
        imports, _, exports = run("llvm-objdump", "-p", path).partition("Export Table:")
        deps = re.findall(r"(?im)DLL Name:\s*(\S+)", imports)
        names = re.findall(r"(?im)^\s*\d+\s+(?:0x)?[\da-f]+\s+(\S+)", exports)
    return [dep.lower() for dep in deps], names, imports


def audit_image(image: Path, platform: str, abi: str) -> None:
    path = str(image.resolve(strict=True))
    windows = platform == "win_amd64"
    mac = platform.startswith("macosx")
    asl_name = "epcsaft_asl.dll" if windows else "libepcsaft_asl.dylib" if mac else "libepcsaft_asl.so"
    asl = image.name == asl_name
    if not asl and not re.fullmatch(r"_core(?:\.[\w-]+)*\." + ("pyd" if windows else "so"), image.name):
        raise ValueError(f"unexpected Engine image: {image.name}")
    if windows:
        deps, names, symbols = windows_tables(path)
    elif mac:
        deps = [line.strip().split(" (compatibility")[0] for line in run("otool", "-L", path).splitlines()[1:]]
        # Strip LC_ID_DYLIB self-id for any MH_DYLIB (including Rust _core.*.so).
        dylib_ids = [line.strip() for line in run("otool", "-D", path).splitlines()[1:] if line.strip()]
        if dylib_ids and deps and deps[0] == dylib_ids[0]:
            deps.pop(0)
        names = [name.removeprefix("_") for name in run("nm", "-gUj", path).splitlines()]
        symbols = run("nm", "-guj", path)
    else:
        dynamic = run("readelf", "-dW", path)
        deps = re.findall(r"\(NEEDED\).*?\[(.*?)\]", dynamic)
        if asl and not re.search(r"\(FLAGS_1\).*\bNODELETE\b", dynamic):
            raise ValueError(f"{image.name} lacks NODELETE")
        names = [line.split()[-1] for line in run("nm", "-D", "--defined-only", path).splitlines() if line.strip()]
        symbols = run("nm", "-D", "--undefined-only", path)
    for dep in deps:
        if FORBIDDEN.search(dep) or not wheel_native.system_library(dep, platform, abi):
            raise ValueError(f"{image.name} has forbidden dependency {dep}")
    if asl and (PYTHON.search(symbols) or any("python" in dep.lower() for dep in deps)):
        raise ValueError(f"{image.name} references Python")
    if re.search(r"(?:^|\s)(?:_+Z\w|_+cxa_(?:throw|begin_catch)|\?\w+@@)", symbols, re.MULTILINE):
        raise ValueError(f"{image.name} imports C++ symbols")
    expected = "funcadd_ASL" if asl else "PyInit__core"
    if names != [expected]:
        raise ValueError(f"{image.name} expected sole export {expected}, found {names}")


def audit(path: Path) -> None:
    if path.suffix != ".whl":
        platform = {"win32": "win_amd64", "darwin": "macosx"}.get(sys.platform, "manylinux_" + host.machine())
        audit_image(path, platform, sys.implementation.cache_tag.replace("cpython-", "cp"))
        return
    _, abi, platform = path.stem.rsplit("-", 2)
    with ZipFile(path) as archive, TemporaryDirectory() as tmp:
        members = []
        for name in archive.namelist():
            with archive.open(name) as stream:
                magic = stream.read(4)
            if (wheel_native.NATIVE_SUFFIX.search(name) or magic == b"\x7fELF"
                    or magic[:2] == b"MZ" or magic in wheel_native.MACH_MAGIC):
                members.append(name)
        if (len(members) != 2 or sum(name.startswith("epcsaft/_core.") for name in members) != 1
                or any(name != "epcsaft/" + Path(name).name for name in members)):
            raise ValueError(f"expected adjacent _core and ASL only, found {members}")
        for name in members:
            image = Path(tmp) / Path(name).name
            data = archive.read(name)
            # Reuse the release reader for architecture, image type and delayed imports.
            for dep in wheel_native.dependencies(data, platform, name):
                if FORBIDDEN.search(dep) or not wheel_native.system_library(dep, platform, abi):
                    raise ValueError(f"{name} has forbidden dependency {dep}")
                if not name.startswith("epcsaft/_core.") and "python" in dep.lower():
                    raise ValueError(f"{name} references Python ({dep})")
            image.write_bytes(data)
            audit_image(image, platform, abi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("artifact", type=Path)
    try:
        audit(parser.parse_args().artifact)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"audit failed: {error}\n")
