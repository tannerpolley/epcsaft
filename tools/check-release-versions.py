#!/usr/bin/env python3
"""Check or update release versions and keep the Engine license and notice in sync."""

import argparse
import json
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERSION_FILE = "engine/VERSION.txt"
RELEASE_VERSION = r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}"
# Each expression captures the prefix and the version, leaving the rest of the file intact.
METADATA = {
    "engine/pyproject.toml": (r'^(version = ")([^"]+)(?="$)',),
    ".zenodo.json": (
        r'^([ \t]*"version": ")([^"]+)(?=",?$)',
        r'^([ \t]*"title": "ePC-SAFT )([^"]+)(?=",?$)',
    ),
    "CITATION.cff": (r"^(version: )(\S+)",),
    "packaging/conda-forge/recipe.yaml": (r"^(  version: )(?!\$)(\S+)",),
    "README.md": (
        r"(\bepcsaft=)([^\s]+)",
        r"(\bfrom the \*\*)([^*\s]+)(?=\*\* source release\b)",
        r"(/releases/download/v)([^/]+)(?=/)",
        r"(\bepcsaft-)([\w.]+?)(?=\.tar\.gz|/data/)",
    ),
    "docs/site/installation.md": (
        r"(\bepcsaft=)([^\s]+)",
        r"(^Install release )(\S+)(?= from the\b)",
    ),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--set", metavar="VERSION", help="set the release version in all release metadata")
    args = parser.parse_args()
    version_path = ROOT / VERSION_FILE
    version = args.set if args.set is not None else version_path.read_text(encoding="utf-8").removesuffix("\n")
    if not re.fullmatch(RELEASE_VERSION, version):
        parser.error(f"expected an X.Y.Z release version, got {version!r}")

    updates = {}
    for name, patterns in METADATA.items():
        path = ROOT / name
        content = path.read_text(encoding="utf-8")
        for pattern in patterns:
            matches = re.findall(pattern, content, re.MULTILINE)
            if not matches:
                raise SystemExit(f"{name}: missing release metadata matching {pattern}")
            observed = {value for _, value in matches}
            if args.set is None and observed != {version}:
                raise SystemExit(f"{name}: expected {version} from {VERSION_FILE}, found {sorted(observed)}")
            content = re.sub(pattern, lambda match: match[1] + version, content, flags=re.MULTILINE)
        updates[path] = content

    recipe = updates[ROOT / "packaging/conda-forge/recipe.yaml"].splitlines()
    source_hashes = [line for line in recipe if line.lstrip().startswith(("release_sha256:", "source_sha256:"))]
    if source_hashes != ["  source_sha256: UNSET_FILL_AT_RELEASE"]:
        raise SystemExit("recipe.yaml must retain the release-time source_sha256 placeholder")
    project_license = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["license"]
    if project_license != "BSD-3-Clause":
        raise SystemExit("pyproject.toml: expected BSD-3-Clause")
    if json.loads(updates[ROOT / ".zenodo.json"])["license"] != project_license:
        raise SystemExit(".zenodo.json: inconsistent project license")
    if f"license: {project_license}" not in updates[ROOT / "CITATION.cff"].splitlines():
        raise SystemExit("CITATION.cff: inconsistent project license")
    engine = tomllib.loads((ROOT / "engine/pyproject.toml").read_text())["project"]
    if engine["license"] != (
        f"{project_license} AND MIT AND Apache-2.0 AND EPL-2.0 AND ISC AND Unicode-3.0 AND Unicode-DFS-2016"
        " AND MPL-2.0 AND LicenseRef-Lucent-ASL AND LicenseRef-NIST"
        " AND LicenseRef-USGS-PHREEQC AND LicenseRef-IAPWS-2009"
    ):
        raise SystemExit("engine/pyproject.toml: inconsistent project or bundled data licenses")
    if args.set is not None:
        for path, content in updates.items():
            path.write_text(content, encoding="utf-8")
        version_path.write_text(f"{version}\n", encoding="utf-8")
    for name in ("LICENSE", "NOTICE"):
        source = (ROOT / name).read_bytes()
        copy = ROOT / "engine" / name
        if args.set is not None:
            copy.write_bytes(source)
        elif not copy.is_file() or copy.read_bytes() != source:
            raise SystemExit(f"engine/{name}: expected an exact copy of {name}")
    print(f"release version {version} {'set' if args.set is not None else 'agrees'} in {len(updates) + 1} files")
    print("Engine LICENSE and NOTICE agree with the repository copies")


if __name__ == "__main__":
    main()
