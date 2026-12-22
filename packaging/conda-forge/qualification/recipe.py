"""Qualify a source build or a matched pair of release artifacts."""

import argparse
import hashlib
import json
import os
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from render_recipe import RECIPE, render, replace_once


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def stage(args):
    rows = json.loads((args.conda_dir / "packages.json").read_bytes())
    matches = [item for item in rows if item["python"] == args.python]
    if len(matches) != 1:
        raise ValueError(f"expected one package for Python {args.python}, found {len(matches)}")
    row = matches[0]
    if (row["platform"], row["revision"], row["archive_sha256"]) != (
        args.platform, args.revision, args.digest
    ):
        raise ValueError("package platform or source mismatch")
    version = row["version"]
    match = re.fullmatch(r"epcsaft-([0-9.]+)-(\w+)\.conda", row["filename"])
    abi = args.python.replace(".", "")
    if not match or match[1] != version or not match[2].startswith(f"py{abi}h"):
        raise ValueError("invalid package filename")
    package = args.conda_dir / row["filename"]
    if sha256(package) != row["sha256"]:
        raise ValueError("package SHA-256 mismatch")
    candidates = list(args.wheel_dir.glob("*.whl"))
    if len(candidates) != 1:
        raise ValueError(f"expected one comparison wheel, found {len(candidates)}")
    wheel = candidates[0]
    output = Path("out") / args.platform
    output.mkdir(parents=True, exist_ok=True)
    shutil.copy2(package, output)
    wheels = Path(os.environ["EPCSAFT_QUALIFICATION_EVIDENCE"]) / "development-wheel"
    wheels.mkdir(parents=True, exist_ok=True)
    shutil.copy2(wheel, wheels)
    return f"epcsaft =={version} {match[2]}", sha256(wheel)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("archive", type=Path)
parser.add_argument("revision")
parser.add_argument("digest")
parser.add_argument("--conda-dir", type=Path)
parser.add_argument("--wheel-dir", type=Path)
parser.add_argument("--platform")
parser.add_argument("--python")
args = parser.parse_args()
options = (args.conda_dir, args.wheel_dir, args.platform, args.python)
if any(options) and not all(options):
    parser.error("prebuilt qualification requires both directories, platform and Python")

text = render(
    RECIPE.read_text(),
    local_archive=args.archive,
    revision=args.revision,
    expected_sha256=args.digest,
)
evidence = 'EPCSAFT_QUALIFICATION_EVIDENCE: ${{ env.get("EPCSAFT_QUALIFICATION_EVIDENCE", default="qualification-evidence") }}'
requirements = "pytest, pyomo, numpy, scipy, pandas, idaes-pse, pip"
if args.conda_dir:
    pin, wheel_digest = stage(args)
    requirements += f", {pin}"
    RECIPE.with_name("build-recipe.yaml").write_text(text, encoding="utf-8")
    header = replace_once(text.split("\nbuild:\n", 1)[0], "  name: epcsaft\n", "  name: qualify-epcsaft\n")
    text = header + f"""
build:
  noarch: generic
  script:
    file: qualification/prepare.py
    env:
      {evidence}
      EPCSAFT_SOURCE_REVISION: "{args.revision}"
      EPCSAFT_SOURCE_SHA256: "{args.digest}"
      EPCSAFT_COMPARISON_WHEEL_SHA256: "{wheel_digest}"

requirements:
  build: [python]

tests:
"""
else:
    text = replace_once(text, "    env:\n", f"    env:\n      {evidence}\n")

test = f"""
  - script:
      file: qualification/run_test.py
      env:
        {evidence}
    requirements:
      run: [{requirements}]
    files:
      source:
        - qualification-runtime/
"""
if args.conda_dir:
    text += test
else:
    text = replace_once(text, "\nabout:\n", test + "\nabout:\n")
RECIPE.with_name("qualification-recipe.yaml").write_text(text, encoding="utf-8")
