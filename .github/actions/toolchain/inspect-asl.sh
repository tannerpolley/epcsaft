#!/usr/bin/env bash
set -euo pipefail
if ! command -v clang-18 >/dev/null; then
    sudo apt-get update -qq
    sudo apt-get install -y --no-install-recommends clang-18
fi
package=$(.venv/bin/python -c 'from pathlib import Path; import epcsaft; print(Path(epcsaft.__file__).parent)')
release="$PWD/engine/rust/target/release"
# inspect.py compiles layout assertions against sibling Cargo outputs. Keep
# these test-only artifacts out of the package and inspect the installed .so.
cmp "$release/libepcsaft_asl.so" "$package/libepcsaft_asl.so"
ln -s "$release/libepcsaft_asl.rlib" "$package/libepcsaft_asl.rlib"
ln -s "$release/deps" "$package/deps"
trap 'rm -f "$package/libepcsaft_asl.rlib" "$package/deps"' EXIT
.venv/bin/python engine/rust/crates/epcsaft-asl/tests/inspect.py "$package/libepcsaft_asl.so"
