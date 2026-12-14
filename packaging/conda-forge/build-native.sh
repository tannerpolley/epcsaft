#!/usr/bin/env bash
set -euo pipefail
source "$RECIPE_DIR/build-env.sh"
python="$BUILD_PREFIX/bin/python"
if [[ $target_platform == osx-* ]]; then
    find "$SRC_DIR/ipopt-source" \( -name config.guess -o -name config.sub \) -exec sh -c 'cp "$BUILD_PREFIX/share/gnuconfig/$(basename "$1")" "$1"' _ {} \;
fi
ipopt_linkage=(--enable-shared --disable-static)
if [[ $target_platform == linux-* ]]; then
    ipopt_linkage=(--enable-static --disable-shared --with-pic)  # hidden in each Engine image (#348)
fi
mkdir -p "$BUILD_PREFIX/epcsaft-ipopt-build"
cd "$BUILD_PREFIX/epcsaft-ipopt-build"
CFLAGS="${CFLAGS:-} -std=gnu11" \
CXXFLAGS="${CXXFLAGS:-} -std=gnu++11" \
CPPFLAGS="${CPPFLAGS:-} -I$PREFIX/include" \
LDFLAGS="${LDFLAGS:-} -L$PREFIX/lib -Wl,-rpath,$PREFIX/lib" \
"$SRC_DIR/ipopt-source/configure" \
    --prefix="$IPOPT_PREFIX" "${ipopt_linkage[@]}" --disable-java --disable-sipopt \
    --disable-linear-solver-loader --without-hsl --without-asl \
    --disable-mpiinit --disable-pardisomkl --without-spral \
    --with-lapack-lflags='-llapack -lblas' \
    --with-mumps-cflags="-I$PREFIX/include/mumps_seq" \
    --with-mumps-lflags="$(pkg-config --libs dmumps_seq)"
jobs=$("$python" "$RECIPE_DIR/build-jobs.py" ipopt)
make -j"$jobs"
make install
# The native cache can be restored under a different work directory.
"$python" - "$IPOPT_PREFIX/lib/pkgconfig/ipopt.pc" "$target_platform" <<'PYTHON'
from pathlib import Path
import re, sys
pc = Path(sys.argv[1])
text = re.sub(r"(?m)^prefix=.*$", r"prefix=${pcfiledir}/../..", pc.read_text())
if sys.argv[2].startswith("osx-"):
    # Meson's LP64 probe calls LAPACK directly and loads staged shared Ipopt.
    text = re.sub(r"(?m)^Libs:.*$", r"\g<0> -llapack -lblas -Wl,-rpath,${libdir}", text)
pc.write_text(text)
PYTHON
if [[ $target_platform == osx-* ]]; then
    ipopt_library=$(basename "$(otool -D "$IPOPT_PREFIX/lib/libipopt.dylib" | tail -n 1)")
    install_name_tool -id "@rpath/$ipopt_library" "$IPOPT_PREFIX/lib/$ipopt_library"
fi
cd "$SRC_DIR"
cp -a engine/build/subprojects/packagefiles/cppad/. engine/build/subprojects/CppAD-20250000.3/
build_dir="$BUILD_PREFIX/epcsaft-native-build"
stage=engine/conda-native
if [[ ${EPCSAFT_QUALIFICATION:-} ]]; then
    "$python" "$RECIPE_DIR/qualification/prepare.py"
fi
meson setup "$build_dir" engine --wrap-mode=nodownload -Depcsaft_build=native
jobs=$("$python" "$RECIPE_DIR/build-jobs.py" native-ninja)
meson compile -C "$build_dir" -j"$jobs" -v
mkdir -p "$stage/cppad"
cp "$build_dir"/libepcsaft_*"$SHLIB_EXT" "$stage/"
cp "$build_dir/build/subprojects/CppAD-20250000.3/cppad/configure.hpp" "$stage/cppad/"
if [[ ${EPCSAFT_QUALIFICATION:-} ]]; then
    "$python" "$RECIPE_DIR/qualification/retain.py" --compile "$build_dir" "$jobs"
fi
