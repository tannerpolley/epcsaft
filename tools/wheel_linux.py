"""Stage notices and identify auditwheel grafts from the pinned Linux build."""
import json
import os
import platform
import subprocess
import sys
from importlib import import_module
from importlib.metadata import distribution, version
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wheel_compliance import ROOT, identity
from wheel_native import engine_members
from wheel_staging import sha256, stage


def notices(output: Path, ceres: Path, mumps: Path, ipopt: Path, highs: Path) -> None:
    engine = ROOT / "engine"
    projects = engine / "build/subprojects"
    (cppad,) = projects.glob("CppAD-*/COPYING")
    asl = projects / "packagefiles/asl"
    mumps /= "share/licenses/mumps"
    nb = distribution("nanobind")
    (license_file,) = [p for p in nb.files or [] if p.as_posix().endswith(".dist-info/licenses/LICENSE")]
    eigen = ROOT / "eigen-3.4.0"
    files = {
        "NOTICE": engine / "NOTICE", "Ipopt": ipopt / "share/licenses/ipopt/LICENSE",
        "MUMPS": mumps / "LICENSE", "PORD": mumps / "README",
        "MUMPS-AMD": mumps / "AMD", "MUMPS-LAPACK": mumps / "LAPACK",
        **{p.name: p for p in mumps.glob("CeCILL-C*.txt")},
        "HiGHS": highs / "LICENSE.txt", "pdqsort": highs / "extern/pdqsort/license.txt",
        "filereaderlp": highs / "highs/io/filereaderlp/LICENSE",
        "CppAD": cppad, "CppAD-EPL": cppad.with_name("epl-2.0.txt"),
        "Eigen-MPL-2.0": eigen / "COPYING.MPL2",
        "Ceres": ceres / "share/licenses/ceres/LICENSE", "nanobind": Path(str(nb.locate_file(license_file))),
        "NIST": engine / "data/superancillary/LICENSE-NIST.md",
        "ASL-funcadd": asl / "funcadd.h", "ASL-stdio1": asl / "stdio1.h",
        "LAPACK": ROOT / "lapack-3.12.0/LICENSE",
    }
    if platform.machine() == "x86_64":
        files["libquadmath"] = Path("/usr/share/licenses/libquadmath/COPYING.LIB.libquadmath")
    else:
        files["Boost"] = Path("/opt/boost/Boost")
    for name, path in files.items():
        (output / name).write_bytes(path.read_bytes())
    (output / "Eigen").write_bytes(b"\n".join(p.read_bytes() for p in sorted(eigen.glob("COPYING.*"))))
    (output / "libgfortran").write_bytes(b"\n".join(
        (Path("/usr/share/licenses/gcc") / name).read_bytes() for name in ("COPYING3", "COPYING.RUNTIME")
    ))
    robin = Path(str(nb.locate_file("nanobind/ext/robin_map/include/tsl/robin_map.h"))).read_bytes()
    (output / "robin-map").write_bytes(robin[:robin.index(b"*/") + 2] + b"\n")


def dependencies(names: list[str], sources: Path) -> dict:
    # auditwheel 6.8.2 inserts the first eight SHA-256 digits BEFORE patchelf.
    # Bind each repaired name to the exact input, not a similar system SONAME.
    (gcc,) = sources.glob("gcc-*.src.rpm")
    lapack = sources / "lapack-3.12.0.tar.gz"
    libraries = {
        "libblas": Path("/opt/netlib/lib/libblas.so.3"),
        "liblapack": Path("/opt/netlib/lib/liblapack.so.3"),
        "libgfortran": Path("/usr/lib64/libgfortran.so.5"),
    }
    if platform.machine() == "x86_64":
        libraries["libquadmath"] = Path("/usr/lib64/libquadmath.so.0")
    result = {}
    for stem, path in libraries.items():
        if stem in {"libblas", "liblapack"}:
            origin, source, notice = "Reference LAPACK 3.12.0", lapack, "LAPACK"
        else:
            origin = subprocess.check_output(["rpm", "-qf", str(path.resolve())], text=True).strip()
            srpm = subprocess.check_output(["rpm", "-qf", "--qf", "%{SOURCERPM}", str(path.resolve())], text=True)
            if srpm != gcc.name:
                raise ValueError(f"wrong corresponding source for {origin}: {srpm}")
            source, notice = gcc, stem
        prefix = f"epcsaft.libs/{stem}-{sha256(path)[:8]}.so."
        matches = [n for n in names if n.startswith(prefix)]
        if len(matches) != 1:
            raise ValueError(f"expected one auditwheel graft from {path} matching {prefix}, found {matches}")
        member = matches[0]
        result[member] = dict(origin=origin, license=f"third-party/{notice}", source=source.name,
                              source_sha256=sha256(source))
    return result


def finish(wheel: Path, archive: Path, commit: str, image: str, build: Path, ceres: Path, mumps: Path,
           ipopt: Path, highs: Path) -> None:
    evidence = Path("/wheel-evidence")
    rules = import_module("check-engine-architecture")
    failures = rules.rule_archive_is_python_free(build) + rules.rule_ipopt_is_hidden(build)
    if failures:
        raise ValueError(failures)
    symbols = rules._archive_symbols([str(p) for p in (mumps / "lib").glob("*.a")])
    with TemporaryDirectory() as tmp, ZipFile(wheel) as z:
        target = identity(z)
        if target["platform"] != os.environ["AUDITWHEEL_PLAT"]:
            raise ValueError(f"wrong repaired platform: {target}")
        deps = dependencies(z.namelist(), Path("/wheel-sources"))
        engine = engine_members(z.namelist(), target["platform"], target["abi"])
        with (evidence / "elf.txt").open("w", encoding="utf-8") as log:
            for member in [*engine.values(), *deps]:
                path = z.extract(member, tmp)
                print(member, file=log, flush=True)
                subprocess.run(["readelf", "-h", "-d", "-V", path], stdout=log, check=True)
                if member in engine.values():
                    lines = subprocess.check_output(["nm", "-D", path], text=True).splitlines()
                    names = {line.split()[-1].split("@")[0] for line in lines if line}
                    if leaks := (names & symbols) | set(filter(rules.IPOPT_SYMBOL.match, names)):
                        raise ValueError(f"exposed solver symbols in {member}: {sorted(leaks)[:5]}")
    deps_file = evidence / "dependencies.json"
    deps_file.write_text(json.dumps(deps, indent=2, sort_keys=True), encoding="utf-8")
    compiler = subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0]
    toolchain = f"{image}, {compiler}, CPython {platform.python_version()}, Meson {version('meson')}, auditwheel {version('auditwheel')}"
    with TemporaryDirectory() as tmp:
        notices(Path(tmp), ceres, mumps, ipopt, highs)
        stage(wheel, archive, commit, toolchain, Path(tmp), deps_file)


if __name__ == "__main__":
    wheel, archive, commit, image, *paths = sys.argv[1:]
    finish(Path(wheel), Path(archive), commit, image, *map(Path, paths))
