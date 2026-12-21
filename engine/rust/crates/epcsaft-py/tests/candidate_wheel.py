"""Exercise the installed wheel without importing the checkout or its editable build."""

import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import venv

CRATE = Path(__file__).resolve().parents[1]


def verify_install() -> None:
    from hashlib import sha256
    import epcsaft
    from epcsaft import _core

    wheel = Path(sys.argv[2])
    extension = Path(_core.__file__).resolve()
    assert extension.is_relative_to(Path(sys.prefix))
    assert _core.__backend__ == "rust"
    assert _core.__version__ == epcsaft.__version__ == sys.argv[3]
    assert _core.provenance() == epcsaft.provenance() == (wheel, sha256(wheel.read_bytes()).hexdigest())
    for error, base in (
        (_core.ParameterError, ValueError),
        (_core.EosError, RuntimeError),
        (_core.DensityStructureError, _core.EosError),
        (_core.ConvergenceError, _core.EosError),
        (_core.DeclarationError, _core.ParameterError),
        (_core.IonicReferenceBackground, _core.ParameterError),
    ):
        assert error.__base__ is base
        assert error.__module__ == "epcsaft._core"
        assert getattr(epcsaft, error.__name__) is error
    library = extension.with_name(
        {"win32": "epcsaft_asl.dll", "darwin": "libepcsaft_asl.dylib"}.get(sys.platform, "libepcsaft_asl.so")
    )
    assert library.is_file()
    print(_core.__backend__, _core.__version__, extension.name, library.name)
    if sys.platform == "linux":
        dynamic = subprocess.check_output(["readelf", "-d", library], text=True)
        assert any("FLAGS_1" in line and "NODELETE" in line for line in dynamic.splitlines())
        print("ASL NODELETE verified")


def isolated(script: Path, *, arrays: bool = False) -> None:
    """A supplied artifact lets several suites inspect the same release build."""
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        if supplied := os.environ.get("EPCSAFT_TEST_WHEEL"):
            wheel = Path(supplied).resolve(strict=True)
        else:
            subprocess.run(
                ["uv", "build", "--wheel", "--python", sys.executable, "--out-dir", root, CRATE.parents[2]],
                cwd=root, check=True,
            )
            (wheel,) = root.glob("*.whl")
        venv.create(root / "env", with_pip=True)
        python = root / "env" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        subprocess.run(
            [python, "-I", "-m", "pip", "install", "--no-index", "--no-deps", wheel], cwd=root, check=True
        )
        if arrays and (numpy_wheel := os.environ.get("EPCSAFT_TEST_NUMPY_WHEEL")):
            subprocess.run([python, "-I", "-m", "pip", "install", "--no-index", "--no-deps", numpy_wheel], check=True)
        version = (CRATE.parents[2] / "VERSION.txt").read_text().strip()
        subprocess.run(
            [python, "-I", script.resolve(), "--verify", wheel, version], cwd=root, check=True
        )


def test_candidate_wheel() -> None:
    isolated(Path(__file__))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--verify"]:
        verify_install()
    else:
        test_candidate_wheel()
