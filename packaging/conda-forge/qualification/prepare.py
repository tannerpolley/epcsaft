"""Stage test inputs and the reference wheel for the Conda comparison."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

runtime = Path("qualification-runtime")
source = runtime / "comparison-source"
source.mkdir(parents=True)
for directory in ("tools", "data", "engine"):
    shutil.copytree(
        directory,
        source / directory,
        ignore=shutil.ignore_patterns(
            "target", "__pycache__", ".venv", "build", "*.egg-info"
        ),
    )
shutil.copy2("uv.lock", source)
identity = {
    "revision": os.environ["EPCSAFT_SOURCE_REVISION"],
    "sha256": os.environ["EPCSAFT_SOURCE_SHA256"],
}
(source / "source-identity.json").write_text(json.dumps(identity), encoding="utf-8")
recipe = Path(os.environ["RECIPE_DIR"])
shutil.copy2(recipe / "run_test.py", runtime / "conda-test.py")
for name in (
    "python-callers.py",
    "platform_names.py",
    "pure-reference.py",
    "binary128-roots.csv",
):
    shutil.copy2(recipe / "qualification" / name, runtime / name)

# Keep the reference wheel outside the package payload and the test-input tree.
wheels = Path(os.environ["EPCSAFT_QUALIFICATION_EVIDENCE"]) / "development-wheel"
if "EPCSAFT_COMPARISON_WHEEL_SHA256" in os.environ:
    wheel, = wheels.glob("*.whl")
    with wheel.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != os.environ["EPCSAFT_COMPARISON_WHEEL_SHA256"]:
        raise ValueError("comparison wheel SHA-256 mismatch")
else:
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "wheel",
            "./engine",
            "--no-deps",
            "--no-build-isolation",
            "--wheel-dir",
            wheels,
        ],
        check=True,
    )
