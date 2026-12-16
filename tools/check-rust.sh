#!/usr/bin/env bash
# Check the Rust candidate against this checkout's C++ oracle.
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"
export PATH="$repo_root/.venv/bin:$PATH" NINJA="$repo_root/tools/locked-ninja"
quiet="$repo_root/tools/quiet"
[[ -f build/environment-wheel/meson-build-dir ]] || "$quiet" "" bash tools/setup.sh --native
build_dir="$(<build/environment-wheel/meson-build-dir)"
"$quiet" "" .venv/bin/meson compile -C "$build_dir" rust_oracle
oracle_bin="$(realpath "$build_dir/rust_oracle")"
report_dir="$repo_root/build/test-results/rust-oracle"
mkdir -p "$report_dir"

cd engine/rust
"$quiet" "" cargo fmt --all -- --check
"$quiet" "" cargo metadata --locked --format-version 1 > /dev/null
"$quiet" "" cargo clippy --workspace --all-targets --locked -- -D warnings
"$quiet" "" cargo clippy --workspace --all-targets --features epcsaft-oracle/live-oracle --locked -- -D warnings
"$quiet" "" cargo test --workspace --locked
"$quiet" "" cargo run --locked -p epcsaft-oracle --bin check_architecture
"$quiet" "" cargo run --locked --release -p epcsaft-oracle --bin epcsaft-oracle -- smoke \
    --oracle "$oracle_bin" --report-dir "$report_dir"
EPCSAFT_RUST_ORACLE_BIN="$oracle_bin" "$quiet" "" cargo test --locked --release \
    -p epcsaft-oracle --features live-oracle --test differential
