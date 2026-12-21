"""Inspect a wheel or individual Engine image without loading it.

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
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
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
        try:
            imports, _, exports = run("llvm-objdump", "-p", path).partition("Export Table:")
        except FileNotFoundError:
            pe = import_module("pefile").PE(path)
            entries = [entry for table in ("DIRECTORY_ENTRY_IMPORT", "DIRECTORY_ENTRY_DELAY_IMPORT")
                       for entry in getattr(pe, table, [])]
            return ([entry.dll.decode().lower() for entry in entries],
                    [item.name.decode() if item.name else "" for item in pe.DIRECTORY_ENTRY_EXPORT.symbols],
                    " ".join(item.name.decode() for entry in entries for item in entry.imports if item.name))
        deps = re.findall(r"(?im)DLL Name:\s*(\S+)", imports)
        names = re.findall(r"(?im)^\s*\d+\s+(?:0x)?[\da-f]+\s+(\S+)", exports)
    return [dep.lower() for dep in deps], names, imports


def mac_tables(path: str) -> tuple[list[str], list[str], str]:
    try:
        linked = run("otool", "-L", path)
    except FileNotFoundError:
        # The release assembler on Linux reads the same tables without Darwin tools.
        macho = import_module("macholib.MachO").MachO(path)
        header, = macho.headers
        table = import_module("macholib.SymbolTable").SymbolTable(macho)
        return ([name for _, _, name in header.walkRelocatables()],
                [name.decode().removeprefix("_") for _, name in table.extdefsyms],
                " ".join(name.decode() for _, name in table.undefsyms))
    deps = [line.strip().split(" (compatibility")[0] for line in linked.splitlines()[1:]]
    # LC_ID_DYLIB is the library's own identity, including for a Rust _core.*.so.
    dylib_ids = [line.strip() for line in run("otool", "-D", path).splitlines()[1:] if line.strip()]
    if dylib_ids and deps and deps[0] == dylib_ids[0]:
        deps.pop(0)
    names = [name.removeprefix("_") for name in run("nm", "-gUj", path).splitlines()]
    return deps, names, run("nm", "-guj", path)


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
        deps, names, symbols = mac_tables(path)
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
    compliance = import_module("wheel_compliance")
    with ZipFile(path) as archive:
        target = compliance.identity(archive)
        images = {}
        compliance.verify_record(archive, native_data=images)
        wheel_native.native_inventory(archive, target["platform"], target["abi"], native_data=images)


def audit_dependencies() -> None:
    """Check the locked registry inputs and the actual release feature graph."""
    root = Path(__file__).resolve().parents[1] / "engine/rust"
    import_module("wheel_compliance").checkout_inputs()
    graph = subprocess.check_output(
        ["cargo", "tree", "--locked", "-p", "epcsaft-py", "-p", "epcsaft-asl",
         "--features", "extension-module", "--edges", "normal,build", "--prefix", "none", "--format", "{p} {f}"],
        cwd=root, text=True,
    )
    if re.search("migration|oracle|adapter", graph, re.IGNORECASE):
        raise ValueError("forbidden migration feature or oracle dependency")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("artifact", type=Path, nargs="?")
    mode.add_argument("--dependencies", action="store_true")
    args = parser.parse_args()
    try:
        if args.dependencies:
            audit_dependencies()
        else:
            audit(args.artifact)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"audit failed: {error}\n")
