"""Prepare the candidate and Darwin wheel inputs from the release source pins."""

import os
import platform
import shutil
import subprocess
import sys
import tarfile
from importlib import import_module
from pathlib import Path

from wheel_compliance import ROOT, STATIC
from wheel_staging import stage_boost

sources = import_module("build-source-set")


def prepare(src: Path, cache: Path, archive: Path, commit: str) -> None:
    version = (ROOT / "engine/VERSION.txt").read_text().strip()
    prefix = f"epcsaft-{version}"
    with tarfile.open(archive) as tar:
        if tar.pax_headers.get("comment") != commit or any(m.name.split("/")[0] != prefix for m in tar):
            raise ValueError("candidate archive differs from checkout")
        tar.extractall(src.parent, filter="data")
    (src.parent / prefix).rename(src)
    if (src / "engine/VERSION.txt").read_text().strip() != version:
        raise ValueError("candidate version differs from checkout")
    (src.parent / "notices").mkdir()
    for name, (url, digest) in sources.pins(ROOT).items():
        if name.startswith(("ceres-", "MUMPS_", "nanobind-")):
            continue  # The prerequisite builders and pip own these downloads.
        if name.endswith(".conda") and platform.machine() != "arm64":
            continue
        path = cache / name
        sources.download(url, path)
        if sources.sha(path) != digest:
            raise ValueError(f"incorrect SHA-256 for {name}")
        if name.startswith("libboost-headers-"):
            stage_boost(path, Path(os.environ["PREFIX"]) / "include", src.parent / "notices/Boost")
        elif name.endswith(".tar.gz"):
            destination = src / "engine/build/subprojects" / name.removesuffix(".tar.gz")
            if name.startswith("Ipopt-"):
                destination = src / "ipopt-source"
            elif name.startswith("eigen-"):
                destination = src / "eigen"
            destination.mkdir()
            subprocess.run(["tar", "-xzf", path, "--strip-components=1", "-C", destination], check=True)


DECIMAL_PROBE = """#include "core/decimal_parse.hpp"
    int main() {
        char text[32];
        double x = 1.;
        auto out = std::to_chars(text, text + 32, x, std::chars_format::fixed);
        double parsed;
        return out.ec != std::errc{} ||
            !epcsaft::core::parse_decimal_double({text, std::size_t(out.ptr - text)}, parsed, true) || parsed != x;
    }"""


def minimum(src: Path) -> str:
    """Probe the libc++ operations used in the Engine before disabling availability diagnostics."""
    from delocate.delocating import _get_macos_min_version

    inputs = [sys.executable, os.environ["FORTRAN_RUNTIME"]]
    minima = [next(v for a, v in _get_macos_min_version(p) if a.lower() == platform.machine()) for p in inputs]
    print(f"Python and Fortran runtime minima: {dict(zip(inputs, map(str, minima), strict=True))}", file=sys.stderr)
    variants = src / "packaging/conda-forge" / f"variants-{os.environ['target_platform']}.yaml"
    base = variants.read_text().split("c_stdlib_version:\n  - '")[1].split(".")[0]
    first = max(int(base), *(v.major + bool(v.minor) for v in minima))
    for major in range(first, int(platform.mac_ver()[0].split(".")[0]) + 1):
        target = f"{major}.0"
        result = subprocess.run(
            ["clang++", "-std=c++17", "-Werror=unguarded-availability", f"-mmacosx-version-min={target}",
             "-I", src / "engine/native", "-x", "c++", "-", "-o", src.parent / "charconv"],
            check=False, text=True, input=DECIMAL_PROBE, stderr=subprocess.PIPE,
        )
        if result.returncode == 0:
            subprocess.run([src.parent / "charconv"], check=True)
            return target
        print(result.stderr, file=sys.stderr)
    raise ValueError("no supported macOS target for Python, Fortran runtime and libc++ floating-point charconv")


def notices(src: Path, cache: Path, ceres: Path, mumps: Path, gcc: Path) -> None:
    engine = src / "engine"
    projects = engine / "build/subprojects"
    (cppad,) = projects.glob("CppAD-*")
    (highs,) = projects.glob("HiGHS-*")
    asl = projects / "packagefiles/asl"
    mumps /= "share/licenses/mumps"
    files = {
        "NOTICE": engine / "NOTICE", "Ipopt": src / "ipopt-source/LICENSE",
        "MUMPS": mumps / "LICENSE", "PORD": mumps / "README", "MUMPS-AMD": mumps / "AMD",
        "MUMPS-LAPACK": mumps / "LAPACK", **{p.name: p for p in mumps.glob("CeCILL-C*.txt")},
        "HiGHS": highs / "LICENSE.txt", "pdqsort": highs / "extern/pdqsort/license.txt",
        "filereaderlp": highs / "highs/io/filereaderlp/LICENSE",
        "CppAD": cppad / "COPYING", "CppAD-EPL": cppad / "epl-2.0.txt",
        "Eigen-MPL-2.0": cache / "Eigen-COPYING.MPL2",
        "Ceres": ceres / "share/licenses/ceres/LICENSE", "nanobind": src / "licenses/nanobind-LICENSE",
        "robin-map": src / "licenses/robin-map-LICENSE", "NIST": engine / "data/superancillary/LICENSE-NIST.md",
        "ASL-funcadd": asl / "funcadd.h", "ASL-stdio1": asl / "stdio1.h",
    }
    dest = src.parent / "notices"
    for name in STATIC - {"Eigen"}:
        shutil.copyfile(files[name], dest / name)
    (dest / "Eigen").write_bytes(b"\n".join(p.read_bytes() for p in sorted((src / "eigen").glob("COPYING.*"))))
    (dest / "GCC").write_bytes(b"\n".join((gcc / f).read_bytes() for f in ("COPYING3", "COPYING.RUNTIME", "COPYING.LIB")))


if __name__ == "__main__":
    source = Path(os.environ["SRC_DIR"])
    downloads = ROOT / "wheel-sources"
    if sys.argv[1] == "prepare":
        prepare(source, downloads, Path(os.environ["ARCHIVE"]), os.environ["COMMIT"])
    elif sys.argv[1] == "minimum":
        print(minimum(source))
    elif sys.argv[1] == "notices":
        notices(source, downloads, *map(Path, sys.argv[2:]))
    else:
        raise SystemExit("expected prepare, minimum or notices")
