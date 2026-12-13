"""Repair one thin macOS Engine wheel. Bind copied files to their actual providers."""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile

from wheel_compliance import ROOT, identity
from wheel_macos import sources
from wheel_native import engine_members, native_inventory, system_library


def check_loader(name, install_id, rpaths, needed):
    expected = "@loader_path/" + Path(name).name if name.endswith(".dylib") else None
    if install_id != expected or rpaths:
        raise ValueError(f"unexpected install ID or rpaths: {name} {install_id} {rpaths}")
    for dep in needed:
        if not dep.startswith("@loader_path/") and not system_library(dep, "macosx", ""):
            raise ValueError(f"external or unresolved install name: {name} -> {dep}")


def check_target(target, minima, arch, python, floor):
    if target["abi"] != python or target["platform"] != "macosx_" + arch:
        raise ValueError(f"wrong ABI or platform: {target}")
    # pip has only whole-major macOS tags from 11 onward.
    major = max(int(floor.split(".")[0]), *(v.major + bool(v.minor) for v in minima))
    if target["tags"] != [f"{python}-{python}-macosx_{major}_0_{arch}"]:
        raise ValueError(f"wrong deployment tag: {target['tags']} (expected {major}.0)")


def dependencies(cache: Path, ipopt: str, copied, gcc: Path):
    (solver,) = cache.glob("Ipopt-releases-*.tar.gz")
    (runtime,) = cache.glob("gcc-darwin-*.tar.gz")
    deps = {f"epcsaft/{ipopt}": {"origin": solver.name.removesuffix(".tar.gz"), "license": "third-party/Ipopt",
                                     "source": solver.name, "source_sha256": sources.sha(solver)}}
    digest = sources.sha(runtime)
    for path in map(Path, copied):
        if not path.resolve().is_relative_to(gcc.resolve()) or not re.fullmatch(
            r"lib(?:gfortran|quadmath|gcc_s|emutls_w)(?:\.\d+)*\.dylib", path.name
        ):
            raise ValueError(f"unknown runtime origin: {path}")
        deps[f"epcsaft/.dylibs/{path.name}"] = {
            "origin": f"Homebrew {runtime.name.removesuffix('.tar.gz')} {path.name}",
            "license": "third-party/GCC", "source": runtime.name, "source_sha256": digest,
        }
    return deps


def repair(work, arch):
    from delocate import tools
    from delocate.delocating import _get_macos_min_version, delocate_wheel
    from delocate.wheeltools import InWheel

    (raw,) = (work / "raw").glob("*.whl")
    lib = work / "src/ipopt-prefix/lib"
    ipopt = Path(tools.get_install_id(str(lib / "libipopt.dylib"))).name
    with InWheel(raw, raw):
        # Same private Ipopt and loader search root as the Darwin Conda stage.
        shutil.copyfile(lib / ipopt, Path("epcsaft") / ipopt)
        for image in [*Path("epcsaft").glob("*.dylib"), *Path("epcsaft").glob("*.so")]:
            for rpath in tools.get_rpaths(image):
                subprocess.run(["install_name_tool", "-delete_rpath", rpath, image], check=True)
            tools.add_rpath(str(image), "@loader_path")
    copied = delocate_wheel(str(raw), str(ROOT / "dist" / raw.name), require_archs=[arch], sanitize_rpaths=True)
    deps = dependencies(ROOT / "wheel-sources", ipopt, copied, Path(os.environ["GCC_PREFIX"]))
    (wheel,) = (ROOT / "dist").glob("*.whl")
    with ZipFile(wheel) as archive:
        target = identity(archive)
        members = native_inventory(archive, target["platform"], target["abi"])
    engine = engine_members(list(members), target["platform"], target["abi"])
    for part in ("native", "asl"):
        if "@loader_path/" + ipopt not in members[engine[part]]["needed"]:
            raise ValueError(f"{part} does not use the private Ipopt")
    minima = []
    with InWheel(wheel, wheel):
        for name, member in members.items():
            if tools.get_archs(name) != {arch}:
                raise ValueError(f"wrong Mach-O slices: {name}")
            ((_, minimum),) = _get_macos_min_version(name)
            minima.append(minimum)
            for rpath in tools.get_rpaths(name):
                subprocess.run(["install_name_tool", "-delete_rpath", rpath, name], check=True)
            if name.endswith(".dylib"):
                tools.set_install_id(name, "@loader_path/" + Path(name).name, ad_hoc_sign=False)
            tools.replace_signature(name, "-")
            subprocess.run(["codesign", "--verify", "--strict", "--verbose=2", name], check=True)
            install_id = tools.get_install_id(name)
            check_loader(name, install_id, tools.get_rpaths(name), member["needed"])
            print(name, arch, minimum, install_id, member["needed"])
    check_target(target, minima, arch, f"cp3{sys.version_info.minor}", os.environ["MACOSX_DEPLOYMENT_TARGET"])
    (ROOT / "wheel-evidence/deps.json").write_text(json.dumps(deps, indent=2) + "\n")


def installed():
    """Load ASL first, then compare dyld's loaded paths to the installed inventory."""
    import ctypes
    from importlib.metadata import distribution

    from engine_identity import ASL, loaded_images

    dist = distribution("epcsaft")
    members = json.loads(dist.read_text("epcsaft-native.json"))["members"]
    expected = {Path(dist.locate_file(name)).resolve(strict=True) for name in members}
    adapter = ctypes.CDLL(str(dist.locate_file(f"epcsaft/{ASL}")))
    if not adapter.funcadd_ASL:
        raise ValueError("missing ASL entry point")
    __import__("epcsaft._core")
    names = {p.name for p in expected}
    actual = {p for p in loaded_images() if p.name in names}
    if actual != expected:
        raise ValueError(f"unexpected or missing loaded images: {actual ^ expected}")
    print("ASL-first loaded images:", *sorted(actual), sep="\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--installed"]:
        installed()
        sys.exit()
    repair(Path(os.environ["SRC_DIR"]).parent, os.environ["PLATFORM"].removeprefix("macosx_"))
