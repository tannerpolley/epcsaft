import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize(("adapter", "probe_first"), [("idaes", True), ("pynumero", True), ("pynumero", False)])
@pytest.mark.parametrize("installed", [True, False], ids=["with-asl", "without-asl"])
def test_pynumero_discovery(tmp_path: Path, adapter: str, probe_first: bool, installed: bool) -> None:
    bin_dir = tmp_path / "idaes" / "bin"
    bin_dir.mkdir(parents=True)
    if installed:
        # Availability checks the discovered path. The mixed NLP test loads and exercises the real library.
        (bin_dir / "pynumero_ASL").touch()
    clean_path = os.pathsep.join(
        entry for entry in os.environ.get("PATH", "").split(os.pathsep)
        if entry and not any(Path(entry).glob("*pynumero_ASL*")) and ".idaes" not in Path(entry).parts
    )
    result = subprocess.run(
        [sys.executable, "-c", """
import ctypes.util
import importlib
import sys
from unittest.mock import patch

from pyomo.contrib.pynumero.asl import AmplInterface

adapter, probe_first, installed = sys.argv[1:]
assert 'idaes' not in sys.modules
find_library = ctypes.util.find_library
with patch('ctypes.util.find_library', side_effect=lambda name: None if name == 'pynumero_ASL' else find_library(name)):
    if probe_first == 'True':
        assert not AmplInterface.available()
    importlib.import_module(f'epcsaft.{adapter}')
    assert AmplInterface.available() == (installed == 'True')
""", adapter, str(probe_first), str(installed)],
        cwd=tmp_path,
        env=os.environ | {"IDAES_DATA": str(bin_dir.parent), "PYOMO_CONFIG_DIR": str(tmp_path / "pyomo"),
                          "PATH": clean_path, "LD_LIBRARY_PATH": ""},
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert ("idaes get-extensions" in result.stderr) == (not installed), result.stderr
