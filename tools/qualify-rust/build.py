"""Stage a locked, unpublished Rust candidate outside the checkout. Dry runs only emit pins."""

import argparse
import hashlib
import json
import os
import re
import runpy
import shutil
import subprocess
import sys
import tarfile
import tomllib
from pathlib import Path
from typing import Any
from urllib.request import urlretrieve
from zipfile import ZipFile

from matrix import MATRIX, valid_tag

ROOT = Path(__file__).resolve().parents[2]
RUST = ROOT / "engine/rust"
MATURIN = "1.16.0"
SYSROOTS = {
    "x86_64": (
        "sysroot_linux-64-2.28-he3f20f0_9.conda",
        "e2c4c08188bc543756ce2cf596b9547a241398b0ddce1cef77aa93847f22a97e",
    ),
    "aarch64": (
        "sysroot_linux-aarch64-2.28-h585391f_9.conda",
        "1bd2db6b2e451247bab103e4a0128cf6c7595dd72cb26d70f7fadd9edd1d1bc3",
    ),
}


def linux_link_args(stage: Path, target: str) -> list[str]:
    """Link both cdylibs against glibc 2.28 without changing host build tools."""
    arch = target.split("-")[0]
    name, checksum = SYSROOTS[arch]
    path = stage / name
    urlretrieve(f"https://conda.anaconda.org/conda-forge/noarch/{name}", path)
    if digest(path) != checksum:
        raise ValueError("Linux sysroot checksum mismatch")
    with ZipFile(path) as archive:
        (payload,) = (
            n
            for n in archive.namelist()
            if n.startswith("pkg-") and n.endswith(".tar.zst")
        )
        archive.extract(payload, stage)
    run("tar", "--zstd", "-xf", payload, cwd=stage)
    root = stage / f"{arch}-conda-linux-gnu/sysroot"
    return ["--", f"-Lnative={root}/usr/lib64", f"-Clink-arg=--sysroot={root}"]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(*cmd: str, cwd: Path = RUST) -> str:
    return subprocess.check_output(cmd, cwd=cwd, text=True).strip()


def install_toolchain() -> tuple[str, ...]:
    # Runner PATH may select standalone Cargo, which ignores rust-toolchain.toml.
    channel = tomllib.loads((RUST / "rust-toolchain.toml").read_text())["toolchain"]["channel"]
    runner = ("rustup", "run", channel)
    try:
        run(*runner, "rustc", "-vV")
    except subprocess.CalledProcessError:
        run("rustup", "toolchain", "install", channel, "--profile", "minimal", "--no-self-update")
    return runner


def pins(strict: bool, features: list[str], runner: tuple[str, ...] = ()) -> dict[str, Any]:
    version = (ROOT / "engine/VERSION.txt").read_text().strip()
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise ValueError("invalid engine/VERSION.txt")
    lock = RUST / "Cargo.lock"
    data = tomllib.loads(lock.read_text())
    if data.get("version") != 4 or not data.get("package"):
        raise ValueError("invalid Cargo.lock")
    compiler = run(*runner, "rustc", "-vV")
    target = next(
        line.split()[1] for line in compiler.splitlines() if line.startswith("host:")
    )
    if strict:
        if re.search("migration|oracle|adapter", ",".join(features), re.IGNORECASE):
            raise ValueError("forbidden migration feature or oracle dependency")
        if run("git", "status", "--porcelain", "--untracked-files=normal", cwd=ROOT):
            raise ValueError("dirty source or Cargo.lock")
        for package in data["package"]:
            if "source" in package and (
                not package["source"].startswith("registry+")
                or not re.fullmatch("[a-f0-9]{64}", package.get("checksum", ""))
            ):
                raise ValueError("unpinned Cargo.lock dependency")
        graph = run(
            *runner,
            "cargo",
            "tree",
            "--locked",
            "-p",
            "epcsaft-py",
            "-p",
            "epcsaft-asl",
            "--edges",
            "normal,build",
            "--prefix",
            "none",
            "--format",
            "{p} {f}",
            *feature_args(["extension-module", *features]),
        )
        if re.search(
            "migration|oracle|adapter", graph + " " + ",".join(features), re.IGNORECASE
        ):
            raise ValueError("forbidden migration feature or oracle dependency")
    return {
        "revision": run("git", "rev-parse", "HEAD"),
        "tree": run("git", "rev-parse", "HEAD^{tree}"),
        "submodules": run(
            "git", "submodule", "status", "--recursive", cwd=ROOT
        ).splitlines(),
        "lock_sha256": digest(lock),
        "uv_lock_sha256": digest(ROOT / "uv.lock"),
        "rustc": compiler,
        "target": target,
        "profile": "release",
        "features": features,
        "abi": f"cp{sys.version_info.major}{sys.version_info.minor}",
        "version": version,
        "maturin": MATURIN,
        "pyo3": [p["version"] for p in data["package"] if p["name"] == "pyo3"],
        "builder": os.environ.get("ImageVersion", sys.platform),
    }


def feature_args(features: list[str]) -> list[str]:
    return ["--features", ",".join(features)] if features else []


def wheel(stage: Path, pin: dict[str, Any], platform: str, runner: tuple[str, ...]) -> Path:
    archive = stage / "source.tar"
    run(
        "git",
        "archive",
        "--output",
        str(archive),
        pin["revision"],
        "engine",
        "data",
        cwd=ROOT,
    )
    with tarfile.open(archive) as source:
        source.extractall(stage, filter="data")
    engine = stage / "engine"
    rust = engine / "rust"
    if digest(rust / "Cargo.lock") != pin["lock_sha256"]:
        raise ValueError("archive lock mismatch")
    shutil.copy2(rust / "rust-toolchain.toml", engine / "rust-toolchain.toml")
    # Use the candidate's PyO3 constructor and descriptor adaptations on archived sources.
    candidate = runpy.run_path(str(rust / "crates/epcsaft-py/candidate/build.py"))
    package = candidate["stage_package"](engine / "candidate")
    target = Path(os.environ.get("CARGO_TARGET_DIR", stage / "target")).resolve()
    # Both images must link against the policy floor, including the Linux Conda input.
    linux = platform.startswith("manylinux") or platform == "linux-64"
    link_args = linux_link_args(stage, pin["target"]) if linux else []
    run(
        *runner,
        "cargo",
        "rustc",
        "--release",
        "--locked",
        "-p",
        "epcsaft-asl",
        "--target-dir",
        str(target),
        *link_args,
        cwd=rust,
    )
    library = {"win32": "epcsaft_asl.dll", "darwin": "libepcsaft_asl.dylib"}.get(
        sys.platform, "libepcsaft_asl.so"
    )
    shutil.copy2(target / "release" / library, package / library)
    project = engine / "pyproject.toml"
    metadata = project.read_text().split("[project]", 1)[1].split("[tool.", 1)[0]
    metadata = metadata.replace(
        'dynamic = ["version"]', f'version = "{pin["version"]}"'
    )
    project.write_text(f"""[build-system]
requires = ["maturin=={MATURIN}"]
build-backend = "maturin"
[project]{metadata}
[tool.maturin]
manifest-path = "rust/crates/epcsaft-py/Cargo.toml"
python-source = "candidate/src"
features = {json.dumps(["extension-module", *pin["features"]])}
module-name = "epcsaft._core"
bindings = "pyo3"
include = [{{path = "epcsaft/{library}", format = "wheel"}}]
""")
    compat = ["--compatibility", "manylinux_2_28"] if linux else []
    run(
        *runner,
        "uvx",
        "--from",
        f"maturin=={MATURIN}",
        "maturin",
        "build",
        "--release",
        "--locked",
        "--interpreter",
        sys.executable,
        "--out",
        str(stage / "dist"),
        *compat,
        "--target-dir",
        str(target),
        *link_args,
        cwd=engine,
    )
    (artifact,) = (stage / "dist").glob("*.whl")
    with ZipFile(artifact) as z:
        names = z.namelist()
        required = {
            f"epcsaft/{library}",
            "epcsaft/_core.pyi",
            "epcsaft/py.typed",
            "epcsaft/data/bundled-packets.json",
        }
        if (
            not required <= set(names)
            or len(
                [n for n in names if re.fullmatch(r"epcsaft/_core\..*\.(so|pyd)", n)]
            )
            != 1
        ):
            raise ValueError("incomplete candidate wheel")
    return artifact


def conda(stage: Path, artifact: Path, job: dict[str, str], version: str) -> Path:
    recipe = stage / "recipe"
    recipe.mkdir()
    (stage / "input").mkdir()
    shutil.copy2(artifact, stage / "input")
    python = job["python"]
    metadata = tomllib.loads((ROOT / "engine/pyproject.toml").read_text())["project"]
    (recipe / "recipe.yaml").write_text(f"""package:
  name: epcsaft
  version: "{version}"
source:
  path: ../input
build:
  number: 0
  string: py{python.replace(".", "")}_0
  script: python -m pip install --no-index --no-deps --no-build-isolation {artifact.name}
requirements:
  build:
    - if: linux
      then: patchelf
  host:
    - python {python}.*
    - pip
  run:
    - python {python}.*
    - if: linux
      then: [libgcc, __glibc >=2.28]
about:
  license: {metadata["license"]}
  license_file: [LICENSE, NOTICE]
""")
    for name in ("LICENSE", "NOTICE"):
        shutil.copy2(ROOT / "engine" / name, stage / "input")
    run(
        "rattler-build",
        "build",
        "--recipe",
        str(recipe / "recipe.yaml"),
        "--target-platform",
        job["platform"],
        "-c",
        "conda-forge",
        "--output-dir",
        str(stage / "out"),
        cwd=stage,
    )
    (result,) = (stage / "out" / job["platform"]).glob("epcsaft-*.conda")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--artifact", choices=[j["artifact"] for j in MATRIX])
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--feature", action="append", default=[])
    args = parser.parse_args()
    stage = args.stage.resolve()
    if stage.is_relative_to(ROOT):
        parser.error("stage must be outside checkout")
    if not args.dry_run and not args.artifact:
        parser.error("--artifact required")
    runner = () if args.dry_run else install_toolchain()
    pin = pins(args.strict or not args.dry_run, args.feature, runner)
    stage.mkdir(parents=True, exist_ok=False)
    manifest = stage / "manifest.json"
    manifest.write_text(json.dumps(pin, indent=2))
    if args.dry_run:
        return
    job = next(j for j in MATRIX if j["artifact"] == args.artifact)
    result = stage / "result.json"
    row = dict(
        job,
        status="failed",
        manifest_sha256=digest(manifest),
        revision=pin["revision"],
        lock_sha256=pin["lock_sha256"],
    )
    result.write_text(json.dumps(row))
    if job["abi"] != pin["abi"] or sys.implementation.name != "cpython":
        parser.error("wrong Python ABI")
    if not pin["pyo3"]:
        parser.error("candidate unavailable: epcsaft-py has no locked PyO3 binding")
    artifact = wheel(stage, pin, job["platform"], runner)
    name, version, python, abi, tag = artifact.stem.split("-")
    if (name, version, python, abi) != (
        "epcsaft",
        pin["version"],
        job["abi"],
        job["abi"],
    ):
        raise ValueError("wrong wheel identity")
    if job["channel"] == "conda":
        target = {
            "linux-64": "x86_64-unknown-linux-gnu",
            "win-64": "x86_64-pc-windows-msvc",
            "osx-arm64": "aarch64-apple-darwin",
            "osx-64": "x86_64-apple-darwin",
        }
        if pin["target"] != target[job["platform"]]:
            parser.error("Conda build must run on the native target")
        artifact = conda(stage, artifact, job, pin["version"])
        tag = job["platform"]
    if not valid_tag(job["platform"], tag):
        raise ValueError("wrong platform tag")
    row.update(status="unverified", tag=tag, sha256=digest(artifact))
    result.write_text(json.dumps(row))


if __name__ == "__main__":
    main()
