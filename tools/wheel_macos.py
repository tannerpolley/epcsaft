"""Prepare the candidate and Darwin wheel inputs from the release source pins."""

import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
from dataclasses import dataclass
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


_HEX40 = re.compile(r"^[0-9a-f]{40}$")
_HEX64 = re.compile(r'"([0-9a-f]{64})"')
_PATCH_FILE = re.compile(r'^\s*file\s+"([^"]+)"\s*$')
_REVISION = re.compile(r"^  revision\s+(\d+)\s*$")
_UPSTREAM_SHA256 = re.compile(r'^  sha256\s+"([0-9a-f]{64})"\s*$')


@dataclass(frozen=True)
class FormulaProvenance:
    upstream_sha256: str
    revision: int
    patches: tuple[str, ...]
    patch_files: tuple[str, ...]
    bottle_sha256s: frozenset[str]


def parse_formula_provenance(text: str) -> FormulaProvenance:
    """Extract source checksum, revision, patch stanzas, and bottle checksums from a Homebrew formula."""
    upstream_shas: list[str] = []
    revision = 0
    patches: list[str] = []
    patch_files: list[str] = []
    bottle_shas: set[str] = set()
    block_kind: str | None = None
    block_indent = ""
    block_lines: list[str] = []
    for line in text.splitlines():
        if block_kind is not None:
            if line == f"{block_indent}end":
                if block_kind == "patch":
                    patches.append("\n".join(block_lines))
                block_kind = None
                block_lines = []
                continue
            if block_kind == "bottle":
                if line.lstrip().startswith("sha256 "):
                    bottle_shas.update(_HEX64.findall(line))
            elif block_kind == "patch":
                block_lines.append(line)
                if match := _PATCH_FILE.match(line):
                    patch_files.append(match.group(1))
            continue
        stripped = line.lstrip()
        indent = line[: len(line) - len(stripped)]
        if indent == "  " and stripped == "bottle do":
            block_kind = "bottle"
            block_indent = indent
            continue
        if indent == "  " and (stripped == "patch do" or stripped.startswith("patch ")):
            if stripped.endswith(" do"):
                block_kind = "patch"
                block_indent = indent
                block_lines = [line]
            else:
                patches.append(line)
            continue
        if match := _UPSTREAM_SHA256.match(line):
            upstream_shas.append(match.group(1))
        elif match := _REVISION.match(line):
            revision = int(match.group(1))
    if block_kind is not None:
        raise ValueError(f"unterminated {block_kind} stanza in formula")
    if len(upstream_shas) != 1:
        raise ValueError(f"expected one upstream sha256 in formula, found {len(upstream_shas)}")
    return FormulaProvenance(
        upstream_sha256=upstream_shas[0],
        revision=revision,
        patches=tuple(patches),
        patch_files=tuple(patch_files),
        bottle_sha256s=frozenset(bottle_shas),
    )


def _sbom_bottle_sha256s(gcc_prefix: Path) -> frozenset[str]:
    sbom_path = gcc_prefix / "sbom.spdx.json"
    if not sbom_path.is_file():
        return frozenset()
    sbom = json.loads(sbom_path.read_text(encoding="utf-8"))
    packages = sbom.get("packages")
    if not isinstance(packages, list):
        return frozenset()
    digests: set[str] = set()
    for pkg in packages:
        if not isinstance(pkg, dict):
            continue
        spdx_id = pkg.get("SPDXID")
        if not isinstance(spdx_id, str) or not spdx_id.startswith("SPDXRef-Bottle-"):
            continue
        checksums = pkg.get("checksums")
        if not isinstance(checksums, list):
            continue
        for entry in checksums:
            if not isinstance(entry, dict) or entry.get("algorithm") != "SHA256":
                continue
            value = entry.get("checksumValue")
            if isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdefABCDEF" for c in value):
                digests.add(value.lower())
    return frozenset(digests)


def verify_gcc_tap(gcc_prefix: Path, core_repo: Path) -> None:
    """Bind homebrew/core to the installed gcc@15 bottle before unpacking corresponding source."""
    receipt = json.loads((gcc_prefix / "INSTALL_RECEIPT.json").read_text(encoding="utf-8"))
    source = receipt.get("source")
    if not isinstance(source, dict):
        raise TypeError("gcc@15 INSTALL_RECEIPT.json missing source metadata")
    tap_head = source.get("tap_git_head")
    if tap_head is not None:
        if not isinstance(tap_head, str) or not _HEX40.match(tap_head):
            raise ValueError(f"invalid gcc@15 tap_git_head: {tap_head!r}")
        current = subprocess.run(
            ["git", "-C", str(core_repo), "rev-parse", "HEAD"],
            check=True,
            text=True,
            capture_output=True,
        ).stdout.strip()
        if current != tap_head:
            subprocess.run(["git", "-C", str(core_repo), "fetch", "--depth=1", "origin", tap_head], check=True)
            subprocess.run(["git", "-C", str(core_repo), "checkout", "--detach", tap_head], check=True)

    installed = parse_formula_provenance((gcc_prefix / ".brew/gcc@15.rb").read_text(encoding="utf-8"))
    tap = parse_formula_provenance((core_repo / "Formula/g/gcc@15.rb").read_text(encoding="utf-8"))
    if (
        installed.upstream_sha256 != tap.upstream_sha256
        or installed.revision != tap.revision
        or installed.patches != tap.patches
    ):
        raise ValueError("installed gcc@15 formula source/patch specification differs from homebrew/core tap")
    for patch_file in installed.patch_files:
        if not (core_repo / patch_file).is_file():
            raise ValueError(f"missing gcc@15 local patch in homebrew/core: {patch_file}")

    sbom_shas = _sbom_bottle_sha256s(gcc_prefix)
    if tap_head is None and not sbom_shas:
        raise ValueError("gcc@15 receipt has null tap_git_head and no bottle SHA-256 in sbom.spdx.json")
    if sbom_shas and not sbom_shas.issubset(tap.bottle_sha256s):
        raise ValueError(
            f"installed gcc@15 bottle SHA-256 {sorted(sbom_shas)} not listed in homebrew/core formula"
        )


if __name__ == "__main__":
    if sys.argv[1] == "verify-gcc-tap":
        verify_gcc_tap(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        source = Path(os.environ["SRC_DIR"])
        downloads = ROOT / "wheel-sources"
        if sys.argv[1] == "prepare":
            prepare(source, downloads, Path(os.environ["ARCHIVE"]), os.environ["COMMIT"])
        elif sys.argv[1] == "minimum":
            print(minimum(source))
        elif sys.argv[1] == "notices":
            notices(source, downloads, *map(Path, sys.argv[2:]))
        else:
            raise SystemExit("expected prepare, minimum, notices or verify-gcc-tap")
