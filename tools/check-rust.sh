#!/usr/bin/env bash
# Check the Rust candidate against this checkout's C++ oracle.
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"
export PATH="$repo_root/.venv/bin:$PATH" NINJA="$repo_root/tools/locked-ninja"
quiet="$repo_root/tools/quiet"

mode="${1:---all}"
if (( $# > 1 )) || [[ ! "$mode" =~ ^--(all|lint-and-test|oracle)$ ]]; then
    echo "usage: $0 [--all|--lint-and-test|--oracle]" >&2
    exit 2
fi

timed() {
    local name="$1" start="$EPOCHREALTIME" status=0
    shift
    "$quiet" "" "$@" || status=$?
    awk -v n="$name" -v s="$start" -v e="$EPOCHREALTIME" 'BEGIN { printf "[rust-%s: %.1f s]\n", n, e - s > "/dev/stderr" }'
    return "$status"
}

if [[ "$mode" != --oracle ]]; then
    cd "$repo_root/engine/rust"
    timed fmt cargo fmt --all -- --check
    "$quiet" "" cargo metadata --locked --format-version 1 > /dev/null
    timed clippy cargo clippy --workspace --all-targets --features epcsaft-oracle/live-oracle --locked -- -D warnings
    if command -v cargo-nextest >/dev/null; then
        timed test cargo nextest run --workspace --locked --no-fail-fast
        # nextest does not run rustdoc tests.
        timed doctest cargo test --workspace --locked --doc
    else
        timed test cargo test --workspace --locked
    fi
    timed arch cargo run --locked -p epcsaft-oracle --bin check_architecture
fi

if [[ "$mode" != --lint-and-test ]]; then
    cd "$repo_root"
    [[ -f build/environment-wheel/meson-build-dir ]] || "$quiet" "" bash tools/setup.sh --native
    build_dir="$(<build/environment-wheel/meson-build-dir)"
    timed oracle-build .venv/bin/meson compile -C "$build_dir" rust_oracle
    oracle_bin="$(realpath "$build_dir/rust_oracle")"
    report_dir="$repo_root/build/test-results/rust-oracle"
    mkdir -p "$report_dir"

    cd engine/rust
    oracle_profile="${EPCSAFT_RUST_ORACLE_PROFILE:-ci-release}"
    flags=(--locked --profile "$oracle_profile" -p epcsaft-oracle --features live-oracle)
    timed oracle-smoke cargo run "${flags[@]}" --bin epcsaft-oracle -- smoke \
        --oracle "$oracle_bin" --report-dir "$report_dir"
    EPCSAFT_RUST_ORACLE_BIN="$oracle_bin" timed oracle-diff cargo test "${flags[@]}" --test differential
fi

if [[ "${RUSTC_WRAPPER:-}" == sccache ]] && command -v sccache >/dev/null; then
    sccache --show-stats
fi
