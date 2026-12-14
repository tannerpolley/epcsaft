#!/usr/bin/env bash
set -euo pipefail
name=ceres
version=2.2.0
url="https://codeload.github.com/ceres-solver/ceres-solver/tar.gz/refs/tags/$version"
digest=12efacfadbfdc1bbfa203c236e96f4d3c210bed96994288b3ff0c8e7c6f350d4
source "$(dirname "$0")/native-source-cache.sh"
cmake -S . -B cmake-build -G Ninja -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DSUITESPARSE=OFF -DLAPACK=OFF -DMINIGLOG=ON -DGFLAGS=OFF -DEIGENSPARSE=ON -DUSE_CUDA=OFF \
    -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF -DBUILD_BENCHMARKS=OFF
cmake --build cmake-build -j "$1"
cmake --install cmake-build
install -Dm644 LICENSE "$prefix/share/licenses/$name/LICENSE"
