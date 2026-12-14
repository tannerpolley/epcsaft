#!/usr/bin/env bash
# Build the Engine from this checkout into build/engine-meson/shared, the Meson tree that
# imports, native tests, tools/native-run and wheels share.
#   (no argument)    install engine/ editable into .venv: the next `import epcsaft` rebuilds
#                    changed native sources, and Python edits need no rebuild
#   --wheel DIR      build one wheel into DIR (new or empty) and print its path: application
#                    pins (tools/refresh-main-wheel); comparisons use prepared environments
#   --manylinux-wheel DIR ARCHIVE COMMIT IMAGE   internal to tools/manylinux-build.sh
#   --install-wheel  build a wheel into build/environment-wheel/, install it non-editably and
#                    record wheel.sha256 and preparation.json, for an analysis that records a
#                    wheel; rerunning setup restores the editable install
#   --native         configure the Meson tree only: tools/native-run then compiles one native
#                    program and never the Python module or a wheel
set -euo pipefail
shopt -s inherit_errexit
cd "$(dirname "${BASH_SOURCE[0]}")/.."
platform=manylinux_2_39_x86_64
if [[ ${1:-} == --manylinux-wheel ]]; then
    [[ $# == 5 && ${AUDITWHEEL_PLAT:-} == "manylinux_2_28_$(uname -m)" &&
       $(getconf GNU_LIBC_VERSION) == 'glibc 2.28' && -n ${SOURCE_DATE_EPOCH:-} ]] ||
        { echo "Run the public Linux build in its pinned image" >&2; exit 2; }
    platform=$AUDITWHEEL_PLAT
fi
python="$PWD/.venv/bin/python"
[[ -x "$python" ]] || { echo "missing root environment: run bash tools/setup.sh" >&2; exit 1; }
# Replace the shim atomically so a concurrent build never reads a partial script.
shim="$(mktemp .venv/bin/.ninja.XXXXXX)"
trap 'rm -f -- "$shim"' EXIT
cat >"$shim" <<'SHIM'
#!/usr/bin/env bash
# epcsaft-ninja-shim
exec "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)/tools/locked-ninja" "$@"
SHIM
chmod +x "$shim"
mv -Tf -- "$shim" .venv/bin/ninja
trap - EXIT
export PATH="$PWD/.venv/bin:$PATH" NINJA="$PWD/tools/locked-ninja"
export CCACHE_BASEDIR="${CCACHE_BASEDIR:-$PWD}" CCACHE_NOHASHDIR="${CCACHE_NOHASHDIR:-1}"
export CCACHE_COMPILERCHECK="${CCACHE_COMPILERCHECK:-content}"

# For HiGHS, Ceres and Ipopt. Engine compiles pass no -j: tools/locked-ninja sizes them under the lock.
build_jobs="$(tools/build-jobs)"

# HiGHS compiles once per toolchain into a shared static build (#319). engine/meson.build
# falls back to the subproject without it; these options repeat the subproject's.
read -r -a cc_command <<<"${CC:-cc}"
read -r -a cxx_command <<<"${CXX:-c++}"
highs_wrap=engine/build/subprojects/highs.wrap
highs_source="$(sed -n 's/^directory = //p' "$highs_wrap")"
highs_options=(--buildtype=release -Db_ndebug=if-release -Ddefault_library=static -Ddo_install=false
    -Dfast_build=true -Dhighsint64=false -Duse_zlib=disabled -Dwith_pybind11=false -Dwith_tests=false)
highs_key="$({
    cat "$highs_wrap"
    printf '%s\n' "${highs_options[*]}" "${cc_command[*]}" "${cxx_command[*]}" \
        "${CPPFLAGS-}" "${CFLAGS-}" "${CXXFLAGS-}" "${LDFLAGS-}"
    meson --version
    for compiler in "${cc_command[0]}" "${cxx_command[0]}"; do
        sha256sum "$(readlink -f "$(command -v "$compiler")")"
    done
} | sha256sum | cut -c 1-16)"
highs_prefix="${XDG_CACHE_HOME:-$HOME/.cache}/epcsaft/${highs_source,,}-$highs_key"
highs_library="$highs_prefix/build/highs/libhighs.a"
mkdir -p "$(dirname "$highs_prefix")"
exec {highs_lock_fd}>"$highs_prefix.lock"
flock "$highs_lock_fd"
if [[ ! -f "$highs_prefix/pkgconfig/epcsaft-highs.pc" || ! -f "$highs_library" ]]; then
    rm -rf -- "$highs_prefix"
    meson subprojects download --sourcedir engine highs >&2
    mkdir -p "$highs_prefix/pkgconfig"
    cp -r "engine/build/subprojects/$highs_source" "$highs_prefix/src"
    tools/quiet "highs setup" meson setup "${highs_options[@]}" "$highs_prefix/build" "$highs_prefix/src"
    tools/quiet "highs compile" meson compile -C "$highs_prefix/build" -j "$build_jobs"
    s="$highs_prefix/src"
    printf '%s\n' 'Name: epcsaft-highs' 'Description: HiGHS for the Engine build' \
        "Version: ${highs_source#HiGHS-}" "Libs: $highs_library" \
        "Cflags: -I$s/extern -I$s/extern/catch -I$s/extern/pdqsort -I$(dirname "$highs_library") -I$s/highs" \
        >"$highs_prefix/pkgconfig/epcsaft-highs.pc"
fi
flock -u "$highs_lock_fd"

ceres="$(bash tools/build-ceres.sh "$build_jobs")"
pkg_path="$(bash tools/build-ipopt.sh "$build_jobs")"

# The HiGHS key hashes the compiler binaries, flags and Meson version. A tree built under another
# key is wiped, so a compiler or HiGHS change cannot link objects Ninja would not rebuild.
toolchain_key="$highs_key:$ceres:$pkg_path"
build_dir="$PWD/build/engine-meson/shared"
[[ "$(cat "$build_dir/toolchain-key" 2>/dev/null)" == "$toolchain_key" ]] || rm -rf -- "$build_dir"
records=build/environment-wheel
mkdir -p "$records"
printf '%s\n' "$build_dir" >"$records/meson-build-dir"
pkg_dirs="$highs_prefix/pkgconfig${pkg_path:+,${pkg_path//:/,}}"
if [[ -f "$build_dir/build.ninja" ]] && ! grep -Fxq "pkg_config_path = $pkg_dirs" "$build_dir/meson-private/cmd_line.txt"; then
    tools/quiet "meson reconfigure" meson setup --reconfigure --clearcache "-Dpkg_config_path=$pkg_dirs" "$build_dir" engine
fi
config=(-C "setup-args=-Dcmake_prefix_path=$ceres" -C "build-dir=$build_dir" -C "setup-args=-Dpkg_config_path=$pkg_dirs")

build_wheel() {
    # Commit-time member timestamps: the same commit and bytes give the same wheel SHA-256,
    # which tools/refresh-main-wheel reads as "unchanged" (while the bundled apt packages are unchanged).
    # auditwheel copies the remaining shared dependencies into epcsaft.libs/, so the wheel runs on
    # the requested glibc baseline without them. HSL never enters the wheel.
    local epoch="${SOURCE_DATE_EPOCH:-$(git log -1 --format=%ct)}"
    rm -rf -- "$1/unrepaired"
    SOURCE_DATE_EPOCH="$epoch" uv build --python "$python" --wheel --no-build-isolation --out-dir "$1/unrepaired" "${config[@]}" engine >&2
    local repaired="$1/unrepaired/repaired"
    SOURCE_DATE_EPOCH="$epoch" auditwheel repair --plat "$platform" -w "$repaired" "$1"/unrepaired/epcsaft-*.whl >&2
    local prefixes
    prefixes=("$ceres" "$(bash tools/build-mumps.sh "$build_jobs")" "${pkg_path%%/lib/pkgconfig*}" "$highs_prefix/src")
    if [[ $platform == manylinux_2_28_* ]]; then
        "$python" tools/wheel_linux.py "$repaired"/epcsaft-*.whl "${@:2}" "$build_dir" "${prefixes[@]}"
        auditwheel show "$repaired"/epcsaft-*.whl | tee /wheel-evidence/auditwheel.txt
    else
        SOURCE_DATE_EPOCH="$epoch" "$python" tools/collect-wheel-licenses.py "$repaired"/epcsaft-*.whl "${prefixes[@]}"
    fi >&2
    mv "$repaired"/epcsaft-*.whl "$1/"
    rm -rf -- "$1/unrepaired"
    find "$1" -maxdepth 1 -name 'epcsaft-*.whl'
}

case "${1:-}" in
"")
    # A wheel record would misidentify the editable build.
    rm -f "$records"/*.whl "$records/wheel.sha256" "$records/preparation.json"
    if "$python" - "$PWD/engine" <<'PY' 2>/dev/null && [[ -f "$build_dir/build.ninja" ]]; then
import json, sys
from importlib.metadata import distribution
url = json.loads(distribution("epcsaft").read_text("direct_url.json") or "{}")
sys.exit(not (url.get("dir_info", {}).get("editable") and url.get("url") == "file://" + sys.argv[1]))
PY
        tools/quiet "meson compile" meson compile -C "$build_dir"
    else
        tools/quiet "editable install" uv pip install --python "$python" --no-deps --no-build-isolation \
            --reinstall-package epcsaft "${config[@]}" -e engine
    fi
    # Serena's C++ server reads the root compile database; the link is the only file at that path.
    [[ ! -e compile_commands.json || -L compile_commands.json ]] && ln -sfn "$build_dir/compile_commands.json" compile_commands.json
    ;;
--native)
    [[ -f "$build_dir/build.ninja" ]] ||
        tools/quiet "meson setup" meson setup "-Dcmake_prefix_path=$ceres" -Db_ndebug=if-release \
            "-Dpkg_config_path=$pkg_dirs" "$build_dir" engine
    ;;
--wheel)
    if (($# != 2)) || [[ -d "$2" && -n "$(ls -A "$2")" ]]; then
        echo "usage: $0 --wheel <new or empty dir>" >&2
        exit 2
    fi
    build_wheel "$2"
    ;;
--manylinux-wheel)
    build_wheel "${@:2}"
    ;;
--install-wheel)
    rm -f "$records"/*.whl "$records/wheel.sha256" "$records/preparation.json"
    wheel="$(build_wheel "$records")"
    tools/quiet "wheel install" uv pip install --python "$python" --no-deps --reinstall-package epcsaft "$wheel"
    "$python" tools/verify-installed-wheel.py --wheel "$wheel"
    sha256sum "$wheel" | cut -d ' ' -f 1 >"$records/wheel.sha256"
    printf '{"build_dir": "%s", "wheel": "%s", "wheel_sha256": "%s"}\n' \
        build/engine-meson/shared "$wheel" "$(<"$records/wheel.sha256")" >"$records/preparation.json"
    ;;
*)
    echo "usage: $0 [--native | --wheel <dir> | --install-wheel]" >&2
    exit 2
    ;;
esac
printf '%s\n' "$toolchain_key" >"$build_dir/toolchain-key"
printf '%s\n' "$python" >"$build_dir/python"
