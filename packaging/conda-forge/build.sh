#!/usr/bin/env bash
set -euo pipefail
if [[ ${target_platform:?} == linux-64 ]]; then
    export EPCSAFT_LINUX_DISTRIBUTION=1
fi
"$PYTHON" -m pip install ./engine --no-deps --no-build-isolation
"$PYTHON" -B "$RECIPE_DIR/licenses.py"
if [[ -n ${EPCSAFT_QUALIFICATION_EVIDENCE:-} ]]; then
    "$PYTHON" "$RECIPE_DIR/qualification/prepare.py"
fi
