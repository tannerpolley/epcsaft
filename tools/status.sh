#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"
if [[ ! -x .venv/bin/python ]]; then
    echo "environment: missing (run bash tools/setup.sh)"
    exit 0
fi
if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    git status --short --branch
    PYTHONPATH=tools .venv/bin/python - <<'PY'
from engine_identity import loaded_identity
identity = loaded_identity()
print("Engine:", identity["backend"], identity["prepared_stage"], identity["version"])
if toolchain := identity["toolchain"]:
    print(toolchain["rustc"].splitlines()[0], toolchain["target"], toolchain["profile"])
    print("Build receipt:", identity["build_configuration_sha256"])
else:
    print("Package:", identity["wheel_sha256"] or [row.get("sha256") for row in identity["conda_package"]])
PY
else
    .venv/bin/python -c 'import epcsaft; from importlib.metadata import version; print(version("epcsaft")); print(epcsaft._core.__file__)'
fi
