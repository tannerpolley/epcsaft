"""Read the repaired wheel's loader graph without executing foreign code.

Inspectors need pyelftools (auditwheel), pefile (delvewheel) or macholib
(delocate) for the formats they consume. A cross-target job needs all three.
"""
import hashlib
import posixpath
import re
from email.parser import Parser
from importlib import import_module
from io import BytesIO
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from typing import Any
from zipfile import ZipFile

engine_identity = import_module("engine_identity")

FORBIDDEN = re.compile("hsl|ma27|ma57|cholmod|spqr|suitesparse|scotch|esmumps|gomp|glog|gflags|unwind|bz2|lzma", re.IGNORECASE)
ELF_SYSTEM = {
    "libc.so.6", "libm.so.6", "libstdc++.so.6", "libgcc_s.so.1", "libdl.so.2",
    "libpthread.so.0", "librt.so.1", "libutil.so.1", "libresolv.so.2", "libz.so.1",
}
# Provided by the Microsoft Visual C++ 2015-2022 Redistributable (proprietary; not bundled).
MSVC_CPP_RUNTIME = ("msvcp140.dll", "msvcp140_1.dll", "msvcp140_2.dll")
PE_SYSTEM = {
    "kernel32.dll", "kernelbase.dll", "advapi32.dll", "user32.dll", "shell32.dll", "ole32.dll",
    "oleaut32.dll", "ws2_32.dll", "bcrypt.dll", "bcryptprimitives.dll", "ntdll.dll", "ucrtbase.dll", "msvcrt.dll",
    "vcruntime140.dll", "vcruntime140_1.dll", *MSVC_CPP_RUNTIME, "rpcrt4.dll", "shlwapi.dll",
    "version.dll", "gdi32.dll", "crypt32.dll", "psapi.dll", "python3.dll",
}
NATIVE_SUFFIX = re.compile(r"\.(?:so(?:\.\d+)*|dll|dylib|pyd)$", re.IGNORECASE)
MACH_MAGIC = {bytes.fromhex(s) for s in ("cffaedfe", "feedfacf", "cafebabe", "cafebabf")}


def native_image(name: str, magic: bytes) -> bool:
    return bool(NATIVE_SUFFIX.search(name) or magic == b"\x7fELF" or magic[:2] == b"MZ" or magic in MACH_MAGIC)


def dependencies(data: bytes, platform: str, name: str) -> list[str]:
    arm = platform.endswith(("arm64", "aarch64"))
    if platform.startswith("manylinux") and data.startswith(b"\x7fELF"):
        from elftools.elf.dynamic import DynamicSection
        from elftools.elf.elffile import ELFFile

        elf = ELFFile(BytesIO(data))
        if (elf.elfclass, elf.little_endian, elf["e_type"], elf["e_machine"]) != (
            64, True, "ET_DYN", "EM_AARCH64" if arm else "EM_X86_64"
        ):
            raise ValueError(f"wrong ELF architecture or type: {name}")
        dynamic = elf.get_section_by_name(".dynamic")
        if not isinstance(dynamic, DynamicSection):
            raise ValueError(f"missing dynamic section in {name}")
        return [tag.needed for tag in dynamic.iter_tags("DT_NEEDED")]  # type: ignore[attr-defined]

    if platform == "win_amd64" and data.startswith(b"MZ"):
        pefile = import_module("pefile")

        pe = pefile.PE(data=data, fast_load=True)
        if (pe.FILE_HEADER.Machine, pe.OPTIONAL_HEADER.Magic) != (0x8664, 0x20B) or not pe.is_dll():
            raise ValueError(f"wrong PE architecture or type: {name}")
        tables = ("DIRECTORY_ENTRY_IMPORT", "DIRECTORY_ENTRY_DELAY_IMPORT")
        pe.parse_data_directories(directories=[pefile.DIRECTORY_ENTRY["IMAGE_" + t] for t in tables])
        imports: list[str] = []
        for table in tables:
            entries = getattr(pe, table, [])
            if pe.OPTIONAL_HEADER.DATA_DIRECTORY[pefile.DIRECTORY_ENTRY["IMAGE_" + table]].VirtualAddress and not entries:
                raise ValueError(f"unreadable {table} in {name}")
            imports.extend(entry.dll.decode("ascii").lower() for entry in entries)
        return imports

    if platform.startswith("macosx") and data[:4] in MACH_MAGIC:
        mach = import_module("macholib.mach_o")
        MachO = import_module("macholib.MachO").MachO

        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "library"
            path.write_bytes(data)
            headers = [h for h in MachO(str(path)).headers if h.header.cputype == (0x100000C if arm else 0x1000007)]
        if len(headers) != 1 or headers[0].header.filetype not in (mach.MH_BUNDLE, mach.MH_DYLIB):
            raise ValueError(f"wrong Mach-O architecture or type: {name}")
        return [path for _, _, path in headers[0].walkRelocatables()]
    raise ValueError(f"wrong native format for {platform}: {name}")


def system_library(dep: str, platform: str, abi: str) -> bool:
    if platform == "win_amd64":
        return dep in PE_SYSTEM or dep == f"python{abi[2:]}.dll" or bool(
            re.fullmatch(r"(?:api|ext)-ms-win-[a-z0-9-]+\.dll", dep)
        )
    if platform.startswith("macosx"):
        return dep.startswith(("/usr/lib/", "/System/Library/")) and posixpath.normpath(dep) == dep
    loader = "ld-linux-aarch64.so.1" if platform.endswith("aarch64") else "ld-linux-x86-64.so.2"
    return dep in ELF_SYSTEM or dep == loader


def rust_wheel(archive: ZipFile) -> bool:
    """Use the same backend markers as runtime identity, before loading any code."""
    headers = [name for name in archive.namelist() if name.endswith(".dist-info/WHEEL")]
    if not headers:
        return False  # Historical binary inventories may have no distribution metadata.
    (header,) = headers
    wheel = archive.read(header).decode()
    fields = Parser().parsestr(wheel)
    metadata = Parser().parsestr(archive.read(header.removesuffix("WHEEL") + "METADATA").decode())
    if len(fields.get_all("Generator", [])) > 1 or len(
        fields.get_all("Backend", []) + metadata.get_all("Backend", [])
    ) > 1:
        raise ValueError("ambiguous Engine wheel backend")
    info = SimpleNamespace(read_text=lambda name: wheel, metadata=metadata)
    return bool(engine_identity._backend(None, info) == "rust")


def engine_members(names: list[str], platform: str, abi: str, *, rust: bool = False) -> dict[str, str]:
    windows = platform == "win_amd64"
    darwin = platform.startswith("macosx")
    prefix = "epcsaft/" if windows else "epcsaft/lib"
    suffix = ".dll" if windows else ".dylib" if darwin else ".so"
    parts = ("asl",) if rust else ("native", "asl", "ipopt_lock")
    libraries = {part: f"{prefix}epcsaft_{part}{suffix}" for part in parts}
    if windows:
        core = f"_core.{abi}-win_amd64.pyd"
    else:
        machine = "darwin" if darwin else platform.split("_", 3)[3] + "-linux-gnu"
        core = f"_core.cpython-{abi[2:]}-{machine}.so"
    libraries["core"] = f"epcsaft/{core}"
    if rust and (extra := set(names).difference(libraries.values())):
        raise ValueError(f"unexpected Rust native members: {sorted(extra)}")
    if missing := set(libraries.values()).difference(names):
        raise ValueError(f"missing Engine native members: {sorted(missing)}")
    return libraries


def native_inventory(archive: ZipFile, platform: str, abi: str, *, native_data=None) -> dict[str, dict[str, Any]]:
    """Both the Python extension and independently loaded ASL are graph roots."""
    rust = rust_wheel(archive)
    images = {}
    members = {}
    by_name = {}
    for name in archive.namelist():
        if FORBIDDEN.search(name):
            raise ValueError(f"forbidden wheel member: {name}")
        if native_data is not None and name in native_data:
            data, sha256 = native_data[name]
        else:
            with archive.open(name) as stream:
                magic = stream.read(4)
                if not native_image(name, magic):
                    continue
                data = magic + stream.read()
            sha256 = hashlib.sha256(data).hexdigest()
        if rust:
            images[name] = data
        if b"/wheel/platlib/lib" in data:
            raise ValueError(f"transient build runpath embedded in {name}")
        key = PurePosixPath(name).name
        if platform == "win_amd64":
            key = key.lower()
        if key in by_name:
            raise ValueError(f"ambiguous bundled library: {key}")
        by_name[key] = name
        members[name] = {"sha256": sha256,
                         "needed": sorted(dependencies(data, platform, name))}

    engine = engine_members(list(members), platform, abi, rust=rust)
    if rust:
        audit = import_module("qualify-rust.audit")
        with TemporaryDirectory() as tmp:
            for name, member in members.items():
                for dep in member["needed"]:
                    if audit.FORBIDDEN.search(dep) or not system_library(dep, platform, abi):
                        raise ValueError(f"{name} has forbidden dependency {dep}")
                    if name == engine["asl"] and "python" in dep.lower():
                        raise ValueError(f"{name} references Python ({dep})")
                image = Path(tmp) / PurePosixPath(name).name
                image.write_bytes(images[name])
                audit.audit_image(image, platform, abi)
        return members

    edges: dict[str, set[str]] = {}
    for name, member in members.items():
        edges[name] = set()
        for dep in member["needed"]:
            if FORBIDDEN.search(dep):
                raise ValueError(f"{name} requires forbidden {dep}")
            if system_library(dep, platform, abi):
                continue
            path = by_name.get(PurePosixPath(dep).name)
            if platform.startswith("macosx") and dep.startswith("@loader_path/"):
                relative = posixpath.join(posixpath.dirname(name), dep.removeprefix("@loader_path/"))
                if path != posixpath.normpath(relative):
                    path = None
            elif platform.startswith("macosx") and dep.startswith("@rpath/"):
                if path and not path.endswith("/" + dep.removeprefix("@rpath/")):
                    path = None
            elif "/" in dep:
                path = None
            if not path:
                raise ValueError(f"{name} requires missing or external library {dep}")
            edges[name].add(path)

    for parent, child in (("core", "native"), ("native", "ipopt_lock"), ("asl", "ipopt_lock")):
        if engine[child] not in edges[engine[parent]]:
            raise ValueError(f"{engine[parent]} does not link {engine[child]}")
    pending = [engine["core"], engine["asl"]]
    seen = set()
    while pending:
        name = pending.pop()
        seen.add(name)
        pending.extend(edges[name] - seen)
    if extra := members.keys() - seen:
        raise ValueError(f"unreferenced native members: {sorted(extra)}")
    return members
