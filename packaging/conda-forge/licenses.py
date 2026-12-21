"""Check the Engine notices and collect those belonging to the installed packets."""

import os
import subprocess
import sys
import tomllib
from pathlib import Path

engine = Path("engine")
project = tomllib.loads((engine / "pyproject.toml").read_text(encoding="utf-8"))[
    "project"
]
for name in project["license-files"]:
    source = engine / name
    if not source.stat().st_size:
        raise ValueError(f"empty notice: {source}")
    if name in ("LICENSE", "NOTICE") and source.read_bytes() != Path(name).read_bytes():
        raise ValueError(f"Engine and repository {name} differ")
subprocess.run(
    [
        sys.executable,
        "-B",
        engine / "tools/stage_bundled_packets.py",
        "verify",
        Path(os.environ["SP_DIR"]) / "epcsaft/data",
        "--licenses",
        "licenses/bundled-packets",
    ],
    check=True,
)
