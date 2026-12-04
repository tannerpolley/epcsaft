#!/usr/bin/env python3
"""Check the release version in its eight published locations."""

import json
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


def check():
    version = tomllib.loads(read("pyproject.toml"))["project"]["version"]
    lock = tomllib.loads(read("uv.lock"))["package"]
    observed = {
        "uv.lock": [item["version"] for item in lock if item["name"] == "epcsaft-workspace"],
        ".zenodo.json": [json.loads(read(".zenodo.json"))["version"]],
    }
    patterns = {
        "engine/meson.build": r"^  version: '([^']+)',",
        "CITATION.cff": r"^version: (\S+)",
        "packaging/conda-forge/recipe.yaml": r"^  version: (?!\$)(\S+)",
        "README.md": r"\bepcsaft=([^\s]+)",
        "docs/site/installation.md": r"\bepcsaft=([^\s]+)",
    }
    for name, pattern in patterns.items():
        observed[name] = re.findall(pattern, read(name), re.MULTILINE)
    # The README also installs a packet directly from the tagged archive.
    archive_versions = re.findall(r"/releases/download/v([^/]+)/|epcsaft-([\w.]+?)(?:\.tar\.gz|/data/)", read("README.md"))
    observed["README.md"] += [left or right for left, right in archive_versions]
    for name, versions in observed.items():
        if not versions or set(versions) != {version}:
            raise SystemExit(f"{name}: expected {version} from pyproject.toml, found {versions}")
    print(f"release version {version} agrees in {len(observed) + 1} locations")


if __name__ == "__main__":
    check()
