"""Build the unshipped Rust wheel in a disposable Engine source tree."""

import argparse
import ast
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parents[3]


def replace_once(text: str, old: str, new: str = "") -> str:
    if text.count(old) != 1:
        raise ValueError(f"unexpected candidate source at {old!r}")
    return text.replace(old, new)


def project_stub(stub: Path) -> None:
    """Keep all pre-fit definitions and the equilibrium declarations after fitting."""
    text = stub.read_text()
    nodes = ast.parse(text).body
    names = [getattr(n, "name", "") for n in nodes]
    fit, starts = names.index("ObservationKind"), names.index("EquilibriumStart")
    lines = text.splitlines(keepends=True)
    selected = []
    for i, node in enumerate(nodes):
        if fit <= i < starts or names[i] in {
            "reaction_log10_reciprocal", "AffineLoading", "SaturationOperand", "SaturationCandidate",
            "SaturationComparison", "SaturationNode", "SaturationSearch", "StabilityTransition",
        }:
            continue
        first = min([node.lineno, *(d.lineno for d in getattr(node, "decorator_list", ()))])
        selected.append("".join(lines[first - 1:node.end_lineno]))
    stub.write_text("\n".join(selected))


def stage_package(root: Path) -> Path:
    source = ENGINE / "src/epcsaft"
    package = root / "src/epcsaft"
    shutil.copytree(source, package, ignore=shutil.ignore_patterns(
        "__pycache__", "*.pyc", "*.so", "*.pyd", "regression.py", "capeopen.py",
    ))
    subprocess.run([sys.executable, "-B", ENGINE / "tools/stage_bundled_packets.py", "stage", package / "data"], check=True)
    init = (package / "__init__.py").read_text()
    init = replace_once(init, "DeclarationError = _core.DeclarationError",
                        "DeclarationError = _core.DeclarationError\nIonicReferenceBackground = _core.IonicReferenceBackground")
    (package / "__init__.py").write_text(init)

    # PyO3 allocates in __new__. Normalize quantities before native allocation.
    for file, names in (
        ("_state_inputs.py", ("ParameterActionDirection", "DensityActionDirection", "PressureActionDirection")),
        ("equilibrium/problem.py", ("ReactionReference", "ReactionLogPolynomial")),
    ):
        inputs = package / file
        text = inputs.read_text()
        for name in names:
            (cls,) = [n for n in ast.parse(text).body if isinstance(n, ast.ClassDef) and n.name == name]
            (constructor,) = [n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__init__"]
            old = ast.get_source_segment(text, constructor)
            new = replace_once(old, "def __init__(self,", "def __new__(cls,")
            new = replace_once(new, ") -> None:", "):")
            new = replace_once(new, "super().__init__(", "return super().__new__(cls, ")
            text = replace_once(text, old, new)
        inputs.write_text(text)

    results = package / "_results.py"
    text = results.read_text()
    # Remove only fit-specific result branches, leaving continuation and state conversion intact.
    lines = text.splitlines(keepends=True)
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.If) and "_core.FitResult" in ast.unparse(node.test):
            for i in range(node.lineno - 1, node.body[-1].end_lineno):
                lines[i] = ""
    text = replace_once("".join(lines), " | _core.FitResult")
    text = replace_once(text, ", _core.FitResult)", ")")
    text = replace_once(text, "import math", "import math\nfrom types import GetSetDescriptorType, MemberDescriptorType")
    results.write_text(replace_once(text, "isinstance(prop, property)",
                                    "isinstance(prop, (property, GetSetDescriptorType, MemberDescriptorType))"))

    saturation = package / "idaes/_saturation.py"
    text = replace_once(saturation.read_text(), "from .. import _core, regression", "from .. import _core")
    saturation.write_text(replace_once(text, "    families = {v: k for k, v in regression._FAMILIES.items()}",
                                       "    from .. import regression\n    families = {v: k for k, v in regression._FAMILIES.items()}"))
    project_stub(package / "_core.pyi")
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
        target = Path(os.environ.get("CARGO_TARGET_DIR", root / "rust/target")).resolve()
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
            if sha256(archive.read(f"epcsaft/{library}")).digest() != sha256(binary.read_bytes()).digest():
                raise ValueError("wheel ASL binary differs from the release build")
        output.mkdir(parents=True, exist_ok=True)
        return Path(shutil.copy2(wheel, output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("dist"))
    print(build(parser.parse_args().out))
