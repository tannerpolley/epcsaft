#!/usr/bin/env bash
# Called inside a fresh manylinux image, with the release git archive unpacked.
set -euo pipefail
version=$1 platform=$2 commit=$3 image=$4
[[ $AUDITWHEEL_PLAT == "$platform" && $platform == "manylinux_2_28_$(uname -m)" ]]
[[ $(getconf GNU_LIBC_VERSION) == 'glibc 2.28' ]]
abi=cp${version//./}
# Meson's Linux export check relinks the extension against an embedding
# libpython. The PyPA interpreters are static, so use uv's shared CPython
# for building and the image's own CPython for the clean installation test.
"/opt/python/$abi-$abi/bin/python" -m venv /opt/tools
export PATH="/opt/tools/bin:$PATH"
python -m pip install --only-binary=:all: uv==0.11.28 cmake==3.31.6 ninja==1.11.1.4
uv venv --no-project --managed-python --python "$version" .venv
uv pip install --python .venv/bin/python --only-binary=:all: meson==1.12.0 meson-python==0.20.0 \
    nanobind==2.12.0 auditwheel==6.8.2 pyelftools==0.33 patchelf==0.19.1.0
export PATH="$PWD/.venv/bin:$PATH" CC=gcc CXX=g++ FC=gfortran
export CFLAGS="${CFLAGS:+$CFLAGS }-fno-fast-math -ffp-contract=off"
export CXXFLAGS="${CXXFLAGS:+$CXXFLAGS }-fno-fast-math -ffp-contract=off -DEIGEN_MPL2_ONLY"
jobs=$(tools/build-jobs)
# Use the same header archives the release source set verifies.
PYTHONPATH=tools python - <<'PY'
import os
from importlib import import_module
from pathlib import Path
from wheel_staging import stage_boost
builder = import_module("build-source-set")
pins = builder.pins(Path.cwd())
archives = [Path("eigen-3.4.0.tar.gz")]
if os.environ["AUDITWHEEL_PLAT"] == "manylinux_2_28_aarch64":
    boost, = (name for name in pins if name.startswith("libboost-headers-"))
    archives.append(Path("/wheel-sources") / boost)
for path in archives:
    url, digest = pins[path.name]
    builder.download(url, path)
    if builder.sha(path) != digest:
        raise ValueError(f"incorrect SHA-256 for {path.name}")
    if path.suffix == ".conda":
        stage_boost(path, Path("/opt/boost/include"), Path("/opt/boost/Boost"))
PY
if [[ $platform == manylinux_2_28_aarch64 ]]; then
    export CXXFLAGS="-I/opt/boost/include $CXXFLAGS"
fi
tar -xzf eigen-3.4.0.tar.gz
cmake -S eigen-3.4.0 -B /tmp/eigen -G Ninja -DBUILD_TESTING=OFF -DCMAKE_INSTALL_PREFIX=/usr/local
cmake --install /tmp/eigen > /wheel-evidence/eigen-install.log
export PKG_CONFIG_PATH="/usr/local/share/pkgconfig:/usr/local/lib/pkgconfig:${PKG_CONFIG_PATH:-}"

# Rebuild the reference sequential LP64 libraries. Both shared objects are
# grafted by auditwheel and have the same corresponding source archive.
sources=/wheel-sources
lapack="lapack-3.12.0"
curl -fsSL --retry 3 https://codeload.github.com/Reference-LAPACK/lapack/tar.gz/refs/tags/v3.12.0 \
    -o "$sources/$lapack.tar.gz"
echo "eac9570f8e0ad6f30ce4b963f4f033f0f643e7c3912fc9ee6cd99120675ad48b  $sources/$lapack.tar.gz" | sha256sum -c
tar -xzf "$sources/$lapack.tar.gz"
cmake -S "$lapack" -B /tmp/lapack -G Ninja -DCMAKE_INSTALL_PREFIX=/opt/netlib -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DCMAKE_SKIP_INSTALL_RPATH=ON -DBUILD_TESTING=OFF -DBUILD_INDEX64=OFF
cmake --build /tmp/lapack -j "$jobs" > /wheel-evidence/lapack-build.log
cmake --install /tmp/lapack
export LDFLAGS="-L/opt/netlib/lib" LD_LIBRARY_PATH="/opt/netlib/lib:${LD_LIBRARY_PATH:-}"
# MUMPS links its examples through the Fortran driver without LDFLAGS.
export LIBRARY_PATH="/opt/netlib/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"

# The GCC toolset links against AlmaLinux's system Fortran runtime.
rpm=gcc-8.5.0-31.el8_10.alma.1.src.rpm
curl -fsSL --retry 3 "https://repo.almalinux.org/vault/8.10/BaseOS/Source/Packages/$rpm" -o "$sources/$rpm"
echo "a348a042f0e712936fe2b58b206ba352c1a12960437fadb5861b990c7ea7f6e2  $sources/$rpm" | sha256sum -c
bash tools/build-engine.sh --manylinux-wheel /dist /candidate/*.tar.gz "$commit" "$image"
