#!/usr/bin/env bash
# Repeat the editable install after changing native sources.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
python="$PWD/.venv/bin/python"
[[ -x "$python" ]] || { echo "missing root environment: run bash tools/setup.sh" >&2; exit 1; }
records=build/environment-wheel

build_wheel() {
    local directory="$1"
    SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-$(git log -1 --format=%ct)}" \
        uv build --python "$python" --wheel --out-dir "$directory" engine >&2
    local wheels=("$directory"/epcsaft-*.whl)
    [[ ${#wheels[@]} == 1 && -f "${wheels[0]}" ]] || return 1
    printf '%s\n' "${wheels[0]}"
}

install=(uv pip install --python "$python" --no-deps --reinstall-package epcsaft)
case "${1:-}" in
"")
    "${install[@]}" -e engine
    rm -f "$records"/*.whl "$records/wheel.sha256" "$records/preparation.json"
    ;;
--wheel)
    if (($# != 2)) || [[ -d "$2" && -n "$(ls -A "$2")" ]]; then
        echo "usage: $0 --wheel <new or empty dir>" >&2
        exit 2
    fi
    build_wheel "$2"
    ;;
--install-wheel)
    rm -f "$records"/*.whl "$records/wheel.sha256" "$records/preparation.json"
    wheel="$(build_wheel "$records")"
    "${install[@]}" "$wheel"
    "$python" tools/verify-installed-wheel.py --wheel "$wheel"
    sha256sum "$wheel" | cut -d ' ' -f 1 >"$records/wheel.sha256"
    "$python" - "$wheel" "$records" <<'PY'
import json, sys
from pathlib import Path
records = Path(sys.argv[2])
data = dict(wheel=sys.argv[1], wheel_sha256=(records / "wheel.sha256").read_text().strip())
(records / "preparation.json").write_text(json.dumps(data) + "\n")
PY
    ;;
*)
    echo "usage: $0 [--wheel <dir> | --install-wheel]" >&2
    exit 2
    ;;
esac
