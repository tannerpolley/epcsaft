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

case "${1:-}" in
"")
    uv pip install --python "$python" --no-deps --reinstall-package epcsaft -e engine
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
    # The prepared analysis environment uses the audited distribution ABI.
    if [[ $(uname -s) == Linux ]]; then export EPCSAFT_LINUX_DISTRIBUTION=1; fi
    wheel="$(build_wheel "$records")"
    # pip records the archive SHA-256 in PEP 610 metadata for verification.
    "$python" -m pip install --no-index --no-deps --force-reinstall "$wheel"
    "$python" tools/verify-installed-wheel.py --wheel "$wheel"
    "$python" - "$wheel" "$records" <<'PY'
import hashlib, json, sys
from pathlib import Path
wheel, records = map(Path, sys.argv[1:])
digest = hashlib.sha256(wheel.read_bytes()).hexdigest()
(records / "wheel.sha256").write_text(digest + "\n")
data = dict(wheel=str(wheel), wheel_sha256=digest)
(records / "preparation.json").write_text(json.dumps(data) + "\n")
PY
    ;;
*)
    echo "usage: $0 [--wheel <dir> | --install-wheel]" >&2
    exit 2
    ;;
esac
