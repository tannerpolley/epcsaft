"""Build the unshipped Rust wheel in a disposable Engine source tree."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parents[3]


def stage_package(root: Path) -> Path:
    """Keep the original DLL setup and provenance without eager physics imports."""
    source = ENGINE / "src/epcsaft"
    package = root / "src/epcsaft"
    package.mkdir(parents=True)
    shutil.copy2(source / "association_schemes.py", package)
    init = (source / "__init__.py").read_text()
    start, identity, end = "from .eos import (", "def provenance(", "__all__ = ("
    for marker in (start, identity, end):
        if init.count(marker) != 1:
            raise ValueError(f"unexpected package initializer at {marker!r}")
    prefix, rest = init.split(start)
    _, rest = rest.split(identity)
    body, _ = rest.split(end)
    exports = (
        "from ._core import (ParameterError, EosError, DensityStructureError, "
        "ConvergenceError, DeclarationError, IonicReferenceBackground)\n\n"
    )
    (package / "__init__.py").write_text(prefix + exports + identity + body)
    return package


def build(output: Path) -> Path:
    output = output.resolve()
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        shutil.copytree(
            ENGINE / "rust", root / "rust", ignore=shutil.ignore_patterns("target", "__pycache__")
        )
        shutil.copy2(root / "rust/rust-toolchain.toml", root / "rust-toolchain.toml")
        for name in ("VERSION.txt", "asl.def", "build/subprojects/packagefiles/asl/asl.exports"):
            (root / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ENGINE / name, root / name)
        version = (root / "VERSION.txt").read_text().strip()
        template = (HERE / "pyproject.toml.in").read_text()
        (root / "pyproject.toml").write_text(template.replace("@VERSION@", version))
        package = stage_package(root)
        target = root / "rust/target"
        env = dict(os.environ, CARGO_TARGET_DIR=str(target))
        subprocess.run(
            ["cargo", "build", "--locked", "--release", "-p", "epcsaft-asl"],
            cwd=root / "rust",
            env=env,
            check=True,
        )
        library = {"win32": "epcsaft_asl.dll", "darwin": "libepcsaft_asl.dylib"}.get(
            sys.platform, "libepcsaft_asl.so"
        )
        binary = target / "release" / library
        shutil.copy2(binary, package / library)
        subprocess.run(
            [
                "maturin",
                "build",
                "--locked",
                "--release",
                "--interpreter",
                sys.executable,
                "--out",
                str(root / "wheels"),
            ],
            cwd=root,
            env=env,
            check=True,
        )
        (wheel,) = (root / "wheels").glob("*.whl")
        with ZipFile(wheel) as archive:
            if archive.read(f"epcsaft/{library}") != binary.read_bytes():
                raise ValueError("wheel ASL binary differs from the release build")
        output.mkdir(parents=True, exist_ok=True)
        return Path(shutil.copy2(wheel, output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("dist"))
    print(build(parser.parse_args().out))
