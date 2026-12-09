#!/usr/bin/env bash
set -euo pipefail
source "$RECIPE_DIR/build-env.sh"
jobs=$("$PYTHON" "$RECIPE_DIR/build-jobs.py" bindings-ninja)
"$PYTHON" -m pip install ./engine -vv --no-deps --no-build-isolation \
    --config-settings=setup-args=--wrap-mode=nodownload \
    --config-settings=setup-args=-Depcsaft_build=python \
    --config-settings=compile-args=-j"$jobs"
"$PYTHON" -B engine/tools/stage_bundled_packets.py verify "$SP_DIR/epcsaft/data" --licenses licenses/bundled-packets
if [[ $target_platform == osx-* ]]; then
    ipopt_library=$(basename "$(otool -D "$IPOPT_PREFIX/lib/libipopt.dylib" | tail -n 1)")
    install -m755 "$IPOPT_PREFIX/lib/$ipopt_library" "$SP_DIR/epcsaft/"
    # The search path Linux sets with patchelf, then an ad hoc signature: dyld refuses an edited arm64 image unsigned.
    for library in "$SP_DIR/epcsaft"/*.so "$SP_DIR/epcsaft"/*.dylib; do
        for path in $(otool -l "$library" | awk '$1 == "cmd" && $2 == "LC_RPATH" {getline; getline; print $2}'); do
            install_name_tool -delete_rpath "$path" "$library"
        done
        install_name_tool -add_rpath @loader_path -add_rpath @loader_path/../../.. "$library"
        codesign -f -s - "$library"
    done
else
    # Rattler adds its prefix lib path after RPATH entries and before RUNPATH entries.
    for library in "$SP_DIR/epcsaft"/*.so; do
        patchelf --force-rpath --set-rpath '$ORIGIN:$ORIGIN/../../..' "$library"
    done
fi
"$PYTHON" "$RECIPE_DIR/licenses.py"
