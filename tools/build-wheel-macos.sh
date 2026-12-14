#!/usr/bin/env bash
# Darwin-only inputs to the existing wheel prerequisite and Conda native builders.
set -euo pipefail
root=$PWD
work=$(mktemp -d "$RUNNER_TEMP/epcsaft.XXXXXXXX")
export SRC_DIR="$work/src" BUILD_PREFIX="$work/build" PREFIX="$work/host" SHLIB_EXT=.dylib
export RECIPE_DIR="$SRC_DIR/packaging/conda-forge" XDG_CACHE_HOME="$work/cache"
export SOURCE_DATE_EPOCH
SOURCE_DATE_EPOCH=$(git log -1 --format=%ct "$COMMIT")
case "$PLATFORM" in
    macosx_arm64) export target_platform=osx-arm64 ;;
    macosx_x86_64) export target_platform=osx-64 ;;
    *) exit 1 ;;
esac
python -m venv "$BUILD_PREFIX"
PATH="$BUILD_PREFIX/bin:$(brew --prefix bash)/bin:$(brew --prefix coreutils)/libexec/gnubin:$PATH"
GCC_PREFIX=$(brew --prefix gcc@15)
export GCC_PREFIX CC=clang CXX=clang++ FC="$GCC_PREFIX/bin/gfortran-15"
python -m pip install 'meson>=1.8' meson-python ninja 'cmake<4' delocate==0.13.0 nanobind==2.12.0
python tools/wheel_macos.py prepare
cd "$SRC_DIR"
export MACOSX_DEPLOYMENT_TARGET FORTRAN_RUNTIME
FORTRAN_RUNTIME=$("$FC" -print-file-name=libgfortran.dylib)
[[ -f $FORTRAN_RUNTIME ]]
MACOSX_DEPLOYMENT_TARGET=$(python tools/wheel_macos.py minimum)
echo "Building $PLATFORM for macOS $MACOSX_DEPLOYMENT_TARGET with $(python -V)"
"$CXX" --version
"$FC" --version

# Use the wheel's static miniglog Ceres and sequential MUMPS. Conda's full
# Ceres and MUMPS packages pull in solver libraries excluded from public wheels.
mkdir -p "$BUILD_PREFIX/share/gnuconfig" "$PREFIX/lib/pkgconfig" "$PREFIX/include"
cp "$(automake --print-libdir)"/config.{guess,sub} "$BUILD_PREFIX/share/gnuconfig/"
cmake -S eigen -B "$work/eigen" -DCMAKE_INSTALL_PREFIX="$PREFIX" -DBUILD_TESTING=OFF
cmake --install "$work/eigen" > "$root/wheel-evidence/eigen.log"
export CMAKE_PREFIX_PATH="$PREFIX" PKG_CONFIG_PATH="$PREFIX/share/pkgconfig:$PREFIX/lib/pkgconfig"
export CXXFLAGS="-I$PREFIX/include -ffp-contract=off -DEIGEN_MPL2_ONLY"
export LDFLAGS="-Wl,-headerpad_max_install_names"
jobs=$(python "$RECIPE_DIR/build-jobs.py" prerequisites)
ceres=$(bash tools/build-ceres.sh "$jobs")
mumps=$(bash tools/build-mumps.sh "$jobs")
export CMAKE_PREFIX_PATH="$ceres:$PREFIX"
ln -s "$mumps/include" "$PREFIX/include/mumps_seq"
fortran_lib=$(dirname "$FORTRAN_RUNTIME")
cat > "$PREFIX/lib/pkgconfig/dmumps_seq.pc" <<PC
Name: dmumps_seq
Description: Pinned sequential MUMPS for Ipopt
Version: $(basename "$mumps" | cut -d- -f2)
Libs: -L$mumps/lib -ldmumps -lmumps_common -lpord -lmpiseq -L$fortran_lib -lgfortran
PC

bash "$RECIPE_DIR/build-native.sh"
# shellcheck source=packaging/conda-forge/build-env.sh
source "$RECIPE_DIR/build-env.sh"
jobs=$(python "$RECIPE_DIR/build-jobs.py" bindings-ninja)
python -m pip wheel ./engine --no-deps --no-build-isolation -w "$work/raw" \
    -Csetup-args=--wrap-mode=nodownload -Csetup-args=-Depcsaft_build=python -Ccompile-args="-j$jobs"
python "$RECIPE_DIR/licenses.py"

# Preserve the patched sources and build recipe for the actual Fortran runtime.
# Bind the core tap to the installed bottle's revision so its local patch matches.
core_repo=$(brew --repository homebrew/core)
[[ -d "$core_repo" ]] || HOMEBREW_NO_AUTO_UPDATE=1 brew tap --force homebrew/core
gcc_tap_head=$(python - "$GCC_PREFIX/INSTALL_RECEIPT.json" <<'PY'
import json, sys
from pathlib import Path
head = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))["source"]["tap_git_head"]
if not isinstance(head, str) or len(head) != 40 or any(c not in "0123456789abcdef" for c in head):
    raise SystemExit(f"invalid gcc@15 tap_git_head: {head!r}")
print(head)
PY
)
if [[ "$(git -C "$core_repo" rev-parse HEAD)" != "$gcc_tap_head" ]]; then
    git -C "$core_repo" fetch --depth=1 origin "$gcc_tap_head"
    git -C "$core_repo" checkout --detach "$gcc_tap_head"
fi
cmp -s "$GCC_PREFIX/.brew/gcc@15.rb" "$core_repo/Formula/g/gcc@15.rb"
HOMEBREW_NO_AUTO_UPDATE=1 HOMEBREW_NO_INSTALL_FROM_API=1 brew unpack --patch --destdir="$work" gcc@15
gcc_source="$work/gcc@15-$("$FC" -dumpfullversion)"
cp "$GCC_PREFIX/.brew/gcc@15.rb" "$gcc_source/"
gtar --sort=name --mtime="@$SOURCE_DATE_EPOCH" --owner=0 --group=0 --numeric-owner \
    -C "$gcc_source" -cf - . | gzip -n > "$root/wheel-sources/gcc-darwin-${gcc_source##*-}.tar.gz"
cd "$root"
python tools/wheel_macos.py notices "$ceres" "$mumps" "$gcc_source"
DYLD_FALLBACK_LIBRARY_PATH="$fortran_lib" python tools/repair_macos.py
python tools/wheel_staging.py --wheel dist/*.whl --archive "$ARCHIVE" --commit "$COMMIT" \
    --toolchain "$(python -V), $("$CXX" --version | head -1), $("$FC" --version | head -1), Meson $(meson --version), $(delocate-wheel --version)" \
    --licenses-dir "$work/notices" --dependencies wheel-evidence/deps.json
mv "$work" "$work.retired"
