"""Build one win_amd64 wheel from the candidate archive and qualify it in isolation."""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import sysconfig
import tarfile
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from wheel_compliance import ROOT, identity
from wheel_native import engine_members
from wheel_windows_sources import IPOPT, builder, provenance

replace_once = import_module("render_recipe").replace_once

def recipe(directory: Path, archive: Path, commit: str, python: str, source: Path = ROOT) -> Path:
    """Specialize a disposable copy, retaining the native and binding build owners."""
    shutil.copytree(source / "packaging/conda-forge", directory)
    for script in ("native.bat", "stage.py"):
        shutil.copy(source / ".github/actions/wheel-windows" / script, directory)
    variants = (directory / "variants.yaml").read_text().splitlines()
    variant, = (v for v in variants if f"'{python}.* " in v)
    (directory / "variants.yaml").write_text(f"python:\n{variant}\n")
    template = directory / "recipe.yaml"
    text = builder.render(template.read_text(), local_archive=archive, revision=commit)
    pins = builder.pins(source)
    # Give rattler an archive extension for the pinned codeload tag.
    (url, digest), = (v for k, v in pins.items() if k.startswith("ceres-solver-"))
    ceres = f"https://github.com/ceres-solver/ceres-solver/archive/refs/tags/{url.rsplit('/', 1)[1]}.tar.gz"
    text = replace_once(text, "\nbuild:\n", f"  - url: {ceres}\n    sha256: {digest}\n"
                        "    target_directory: ceres-source\n\nbuild:\n")
    text = replace_once(text, '"build-native.bat"', '"native.bat"')
    text = replace_once(text, "          EPCSAFT_SOURCE_REVISION:",
                        '          WHEEL_STAGE: ${{ env.get("WHEEL_STAGE") }}\n          EPCSAFT_SOURCE_REVISION:')
    text = text.replace("          EPCSAFT_BUILD_JOBS:",
                        '          SOURCE_DATE_EPOCH: ${{ env.get("SOURCE_DATE_EPOCH") }}\n          EPCSAFT_BUILD_JOBS:')
    template.write_text("".join(line for line in text.splitlines(True) if "- ceres-solver " not in line))
    # The dense KKT probe links the provider directly on Windows. An import
    # library for private Ipopt does not export its LAPACK dependencies.
    with (directory / "build-env.bat").open("a") as env:
        env.write('\nset "LINK=%LINK% /DEFAULTLIB:openblas.lib"\n')
    bindings = directory / "build.bat"
    script = replace_once(bindings.read_text(), "pip install ./engine", 'pip wheel -w "%WHEEL_STAGE%" ./engine')
    script = replace_once(script, '"%PYTHON%" -B engine/tools/stage_bundled_packets.py',
                          'for %%F in ("%WHEEL_STAGE%\\*.whl") do "%PYTHON%" -m pip install --no-deps "%%F"\n'
                          'if errorlevel 1 exit /b 1\n"%PYTHON%" -B engine/tools/stage_bundled_packets.py')
    bindings.write_text(script + '\nif errorlevel 1 exit /b 1\n"%PYTHON%" "%RECIPE_DIR%\\stage.py"\n')
    return template


def compiler_identity(log: str) -> str:
    # build-ipopt-win.sh probes these drivers in order. InstalledDir includes the scratch path.
    drivers = ("CC", "CXX", "F77")
    probes = re.findall(r"^((?:clang|flang) version \S+)[ \t]*\nTarget: (\S+)[ \t]*$", log, re.MULTILINE)
    if len(probes) != len(drivers):
        raise ValueError("expected three Windows compiler versions and targets")
    return "\n".join(f"{driver}: {version}, Target: {target}" for driver, (version, target) in zip(drivers, probes))


def check_import_library(data: bytes, dll: str) -> None:
    if not data.startswith(b"!<arch>\n") or dll.encode() + b"\0" not in data.lower():
        raise ValueError(f"wrong COFF import library for {dll}")


def repair(stage: Path, output: Path, abi: str) -> Path:
    raw, = stage.glob("*.whl")
    with ZipFile(raw) as archive:
        target = identity(archive)
        if (target["platform"], target["abi"]) != ("win_amd64", abi):
            raise ValueError(f"unexpected Windows wheel: {raw.name}")
        for path in engine_members(archive.namelist(), "win_amd64", abi).values():
            if path.endswith(".dll"):
                check_import_library(archive.read(path[:-4] + ".lib"), Path(path).name)
    check_import_library((stage / Path(IPOPT).with_suffix(".lib")).read_bytes(), IPOPT)
    # Analyze ASL as a second entry point. Preserve Engine names and the
    # literal openblas target of the BLAS/LAPACK PE export forwarders.
    subprocess.run([sys.executable, "-m", "delvewheel", "repair", "--ignore-existing",
                    "--analyze-existing", "--with-mangle", "--no-mangle", "openblas.dll",
                    "--exclude", "msvcp140.dll", "--add-path", stage, "-w", output, raw], check=True)
    wheel, = output.glob("*.whl")
    return wheel


def clean_environment(python: Path) -> dict:
    keep = {"SYSTEMROOT", "WINDIR", "TEMP", "TMP", "USERPROFILE", "APPDATA", "LOCALAPPDATA", "PROGRAMDATA"}
    env = {k: v for k, v in os.environ.items() if k.upper() in keep}
    env["PATH"] = os.pathsep.join(map(str, (python.parent, Path(env["SYSTEMROOT"]) / "System32")))
    env.update(PYTHONNOUSERSITE="1", PYTHONUTF8="1")
    return env


def qualify(candidate: Path, scratch: Path, wheel: Path, evidence: Path) -> None:
    venv = scratch / "clean"
    subprocess.run([sys.executable, "-m", "venv", venv], check=True)
    python = venv / "Scripts/python.exe"
    env = clean_environment(python)
    tools = candidate / "tools"
    with (evidence / "installed.txt").open("w", encoding="utf-8") as log:
        def run(*args):
            result = subprocess.run([python, *args], check=False, cwd=venv, env=env, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
            print(result.stdout, flush=True)
            print(result.stdout, file=log, flush=True)
            result.check_returncode()

        run("-m", "pip", "install", "--only-binary=:all:", wheel, "pefile")
        run("-m", "pip", "check")
        run(tools / "verify-installed-wheel.py", "--wheel", wheel)
        run("-I", tools / "wheel_windows_smoke.py", "asl-first")
        run("-m", "pip", "install", f"epcsaft[idaes] @ {wheel.as_uri()}", "pytest")
        run("-m", "pip", "check")
        frozen = candidate / "engine/tests/test_release_compatibility.py"
        run("-m", "pytest", "-q", f"{frozen}::test_frozen_property_v5", f"{frozen}::test_frozen_equilibrium_v9")


def build(rattler: Path, python: str, platform: str, commit: str, archive: Path) -> None:
    if platform != sysconfig.get_platform().replace("-", "_") or python != sysconfig.get_python_version():
        raise ValueError("runner interpreter does not match requested target")
    if commit != subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip():
        raise ValueError("candidate commit differs from checkout")
    epoch = subprocess.check_output(["git", "show", "-s", "--format=%ct", "HEAD"], text=True).strip()
    os.environ["SOURCE_DATE_EPOCH"] = epoch
    version = (ROOT / "engine/VERSION.txt").read_text().strip()
    if archive.name != f"epcsaft-{version}.tar.gz":
        raise ValueError("candidate filename differs from checkout")
    output, sources, evidence = (ROOT / name for name in ("dist", "wheel-sources", "wheel-evidence"))
    for path in (output, sources, evidence):
        path.mkdir(exist_ok=True)
        if any(path.iterdir()):
            raise ValueError(f"expected an empty output directory: {path}")
    with TemporaryDirectory(dir=os.environ["RUNNER_TEMP"]) as tmp:
        scratch = Path(tmp)
        candidate = scratch / f"epcsaft-{version}"
        # Use archive bytes for D1 license checks, even on autocrlf checkouts.
        with tarfile.open(archive) as tar:
            if tar.pax_headers.get("comment") != commit or any(m.name.split("/")[0] != candidate.name for m in tar):
                raise ValueError("candidate archive differs from requested commit")
            tar.extractall(scratch, members=(m for m in tar if m.isfile()), filter="data")
        stage, cache = scratch / "stage", scratch / "cache"
        stage.mkdir()
        template = recipe(scratch / "recipe", archive, commit, python, candidate)
        subprocess.run([rattler, "build", "--recipe", template, "--target-platform", "win-64",
                        "--variant-config", template.with_name("variants-win-64.yaml"), "-c", "conda-forge",
                        "--output-dir", scratch / "out", "--test", "skip"],
                       env=dict(os.environ, WHEEL_STAGE=str(stage), RATTLER_CACHE_DIR=str(cache)), check=True)
        for file in ("compilers.txt", "dll.txt"):
            shutil.copy(stage / file, evidence)
        abi = "cp" + python.replace(".", "")
        wheel = repair(stage, output, abi)
        dependencies = provenance(wheel, abi, stage, cache / "pkgs", sources)
        deps = evidence / "deps.json"
        deps.write_text(json.dumps(dependencies, indent=2, sort_keys=True))
        compiler = compiler_identity((evidence / "compilers.txt").read_text(encoding="utf-8"))
        subprocess.run([sys.executable, candidate / "tools/wheel_staging.py", "--wheel", wheel,
                        "--archive", archive, "--commit", commit, "--toolchain", compiler,
                        "--licenses-dir", stage / "notices", "--dependencies", deps], check=True)
        qualify(candidate, scratch, wheel, evidence)
        (evidence / "SHA256SUMS").write_text(f"{builder.sha(wheel)}  {wheel.name}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rattler", type=Path)
    parser.add_argument("python", choices=["3.12", "3.13", "3.14"])
    parser.add_argument("platform", choices=["win_amd64"])
    parser.add_argument("commit")
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    build(args.rattler, args.python, args.platform, args.commit, args.archive.resolve())
