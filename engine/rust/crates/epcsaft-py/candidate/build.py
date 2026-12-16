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


def definitions(source: Path, names: str) -> str:
    """Copy complete definitions from their owner, in dependency order."""
    text = source.read_text(encoding="utf-8")
    declarations = ast.parse(text).body
    copied = []
    for name in names.split():
        matches = [
            node for node in declarations
            if isinstance(node, ast.FunctionDef) and node.name == name
            or isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets)
        ]
        (node,) = matches
        copied.append(ast.get_source_segment(text, node))
    return "\n\n".join(copied)


def project_stub(stub: Path) -> None:
    text = stub.read_text(encoding="utf-8")
    nodes = ast.parse(text).body
    names = [getattr(node, "name", "") for node in nodes]
    keep = set("""
        AmountKind SpeciesReference NeutralReferenceDeclaration ReferenceSourceBasis ReactionReference
        AmountSpec SolidSpec DifferenceCheck ConditioningObservation NumericalRank NeutralReferenceStatus
        caloric_asl_rows property_asl_rows property_asl_record ionic_reference_asl_record SpeciesActivities
    """.split())
    for name in keep | {"PhaseKind", "ResidualEnergyAction", "ObservationKind"}:
        if names.count(name) != 1:
            raise ValueError(f"unexpected stub declaration for {name}")
    before = names.index("PhaseKind")
    start, end = names.index("ResidualEnergyAction"), names.index("ObservationKind")
    lines = text.splitlines(keepends=True)
    selected = []
    for i, node in enumerate(nodes):
        if isinstance(node, ast.AnnAssign) and node.target.id != "GAS_CONSTANT_J_PER_MOL_K":
            continue
        if i < before or start <= i < end or names[i] in keep:
            selected.append("".join(lines[node.lineno - 1:node.end_lineno]))
    stub.write_text("\n".join(selected), encoding="utf-8")


def stage_package(root: Path) -> Path:
    source = ENGINE / "src/epcsaft"
    package = root / "src/epcsaft"
    shutil.copytree(source, package, ignore=shutil.ignore_patterns(
        "__pycache__", "*.pyc", "*.so", "*.pyd", "equilibrium", "regression.py", "state_point.py", "capeopen.py",
    ))
    subprocess.run([sys.executable, "-B", ENGINE / "tools/stage_bundled_packets.py", "stage", package / "data"], check=True)
    init = (package / "__init__.py").read_text()
    eos = (package / "eos.py").read_text()
    for name in ("Superancillary", "DensityPathologyReport"):
        eos = replace_once(eos, f"{name} = _core.{name}\n")
        init = replace_once(init, f"    {name},\n")
        init = replace_once(init, f'"{name}",')
    init = replace_once(init, "from .state_point import StatePoint, StatePointError", "from ._units import StatePointError")
    init = replace_once(init, '    "StatePoint",\n')
    init = replace_once(init, "DeclarationError = _core.DeclarationError",
                        "DeclarationError = _core.DeclarationError\nIonicReferenceBackground = _core.IonicReferenceBackground")
    (package / "__init__.py").write_text(init)
    (package / "eos.py").write_text(eos)

    inputs = package / "_state_inputs.py"
    text = replace_once(inputs.read_text(), "from .equilibrium.problem import _index, _vector",
                        definitions(source / "equilibrium/problem.py", "_index _vector"))
    # PyO3 allocates in __new__. Normalize optional quantities before native allocation.
    for name in ("ParameterActionDirection", "DensityActionDirection", "PressureActionDirection"):
        (cls,) = [n for n in ast.parse(text).body if isinstance(n, ast.ClassDef) and n.name == name]
        (constructor,) = [n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__init__"]
        old = ast.get_source_segment(text, constructor)
        new = replace_once(old, "def __init__(self,", "def __new__(cls,")
        new = replace_once(new, ") -> None:", "):")
        new = replace_once(new, "super().__init__(", "return super().__new__(cls, ")
        text = replace_once(text, old, new)
    inputs.write_text(text)

    results = package / "_results.py"
    text = replace_once(results.read_text(), "from .state_point import _PARTIAL_MOLAR, _STATE_FIELDS",
                        definitions(source / "state_point.py", "_FIELDS _BULK_FIELDS _STATE_FIELDS _PROPERTY _CALORICS _PARTIAL_MOLAR"))
    text = replace_once(text, "type _Result = _core.StateBatch | _core.EquilibriumResult | _core.ContinuationResult | _core.FitResult",
                        "type _Result = _core.StateBatch")
    text = replace_once(text, "(_core.StateBatch, _core.EquilibriumResult, _core.ContinuationResult, _core.FitResult)", "(_core.StateBatch,)")
    text = replace_once(text, "import math", "import math\nfrom types import GetSetDescriptorType")
    results.write_text(replace_once(text, "isinstance(prop, property)", "isinstance(prop, (property, GetSetDescriptorType))"))

    saturation = package / "idaes/_saturation.py"
    text = replace_once(saturation.read_text(), "from .. import _core, regression", "from .. import _core")
    saturation.write_text(replace_once(text, "    families = {v: k for k, v in regression._FAMILIES.items()}",
                                       "    from .. import regression\n    families = {v: k for k, v in regression._FAMILIES.items()}"))
    idaes = package / "idaes/__init__.py"
    text = replace_once(idaes.read_text(), "from ._saturation import PureSaturation, pure_saturation_pressure, pure_saturation_temperature\n")
    for name in ("PureSaturation", "pure_saturation_pressure", "pure_saturation_temperature"):
        text = replace_once(text, f'    "{name}",\n')
    idaes.write_text(text)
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
            if sha256(archive.read(f"epcsaft/{library}")).digest() != sha256(binary.read_bytes()).digest():
                raise ValueError("wheel ASL binary differs from the release build")
        output.mkdir(parents=True, exist_ok=True)
        return Path(shutil.copy2(wheel, output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("dist"))
    print(build(parser.parse_args().out))
