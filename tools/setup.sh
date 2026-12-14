#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"

# Local machines only: let worktrees share ccache hits and keep at least 25 GiB (#592). Never lowers a
# larger or unlimited (0) size.
if [[ -z "${CI:-}" && -z "${CCACHE_MAXSIZE:-}" ]] && command -v ccache >/dev/null; then
    ccache --set-config hash_dir=false
    ccache --set-config compiler_check=content
    # Printed as "5.0 GB" or "25.0 GiB".
    if ccache --get-config max_size | awk '{ power = index("kmgt", tolower(substr($2, 1, 1)))
        exit !($1 > 0 && $1 * ($2 ~ /iB$/ ? 1024 : 1000) ^ power < 25 * 1024 ^ 3) }'; then
        ccache --set-config max_size=25Gi
    fi
fi

uv sync --python 3.13 --all-packages --no-install-workspace --locked --inexact
bash data/tools/restore_feos.sh
bash tools/quiet "packets" .venv/bin/python data/tools/validate_packets.py
bash tools/build-engine.sh "$@"
