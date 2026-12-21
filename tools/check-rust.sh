#!/usr/bin/env bash
# Check the locked Engine workspace.
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"
export PATH="$repo_root/.venv/bin:$PATH"
quiet="$repo_root/tools/quiet"

if (( $# )); then echo "usage: $0" >&2; exit 2; fi

timed() {
    local name="$1" start="$EPOCHREALTIME" status=0
    shift
    "$quiet" "" "$@" || status=$?
    awk -v n="$name" -v s="$start" -v e="$EPOCHREALTIME" 'BEGIN { printf "[rust-%s: %.1f s]\n", n, e - s > "/dev/stderr" }'
    return "$status"
}

cd "$repo_root/engine/rust"
timed metadata cargo metadata --locked --format-version 1
timed dependencies python3 "$repo_root/tools/audit_wheel.py" --dependencies
timed fmt cargo fmt --all -- --check
timed clippy cargo clippy --locked --workspace --all-targets -- -D warnings
timed extension cargo clippy --locked -p epcsaft-py --features extension-module --lib -- -D warnings
timed test cargo test --locked --workspace --all-targets --no-fail-fast
timed doctest cargo test --locked --workspace --doc
timed arch cargo run --locked -p epcsaft-architecture --bin check_architecture

if [[ "${RUSTC_WRAPPER:-}" == sccache ]] && command -v sccache >/dev/null; then
    sccache --show-stats
fi
