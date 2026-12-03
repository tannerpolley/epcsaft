#!/usr/bin/env bash
# Linux source builds with the sequential Debian/Ubuntu MUMPS archives.
set -euo pipefail
jobs=$1
version=3.14.20
digest=43bddd6fa793b1694aa94d6129fe3e4a8d452d97a84ef5f2ff721c8047c75605
mumps_archives=(libdmumps_seq.a libmumps_common_seq.a libpord_seq.a libmpiseq_seq.a)
read -ra cc_command <<<"${CC:-cc}"
mumps_libraries=()
for library in "${mumps_archives[@]}" libesmumps-7.0.so libscotch-7.0.so libscotcherr-7.0.so; do
    if ! path=$("${cc_command[@]}" "-print-file-name=$library") || [[ $path != /* || ! -f $path ]]; then
        echo "${CC:-cc} could not locate $library (got '$path')" >&2
        exit 1
    fi
    mumps_libraries+=("$path")
done
static_ipopt() {
    local libdir flags archive stem
    pkg-config --exact-version="$version" ipopt &&
        libdir=$(pkg-config --variable=libdir ipopt) &&
        [[ -f $libdir/libipopt.a && ! -e $libdir/libipopt.so ]] &&
        flags=$(pkg-config --libs ipopt) || return 1
    for archive in "${mumps_archives[@]}"; do
        stem=${archive#lib}
        stem=${stem%.a}
        if [[ " $flags " == *" -l$stem "* || $flags =~ lib${stem}[^[:space:]]*\.so ]]; then
            return 1
        fi
        [[ " $flags " == *"/$archive "* ]] || return 1
    done
}
# Print the search path for both the release and instrumented Engine builds.
if static_ipopt; then
    printf '%s\n' "${PKG_CONFIG_PATH:-}"
    exit 0
fi
key="$({
    sha256sum < "$0"
    for compiler in "${CC:-cc}" "${CXX:-c++}" "${FC:-gfortran}"; do
        read -ra command <<<"$compiler"
        "${command[@]}" --version
        printf '%s\n' "$compiler"
    done
    printf '%s\n' "${CPPFLAGS-}" "${CFLAGS-}" "${CXXFLAGS-}" "${FCFLAGS-}" "${LDFLAGS-}"
} | sha256sum | cut -c 1-16)"
prefix="${XDG_CACHE_HOME:-$HOME/.cache}/epcsaft/ipopt-$version-$key"
mkdir -p "$(dirname "$prefix")"
exec {lock}>"$prefix.lock"
flock "$lock"
printf '%s\n' "$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
if [[ -f "$prefix/lib/pkgconfig/ipopt.pc" ]] && PKG_CONFIG_PATH="$prefix/lib/pkgconfig" static_ipopt; then
    exit 0
fi
exec >&2
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
curl --fail --location --retry 3 --output ipopt.tar.gz "https://codeload.github.com/coin-or/Ipopt/tar.gz/refs/tags/releases/$version"
echo "$digest  ipopt.tar.gz" | sha256sum --check
tar -xzf ipopt.tar.gz --strip-components=1
./configure --prefix="$prefix" --enable-static --disable-shared --with-pic --disable-java --disable-sipopt \
    --disable-mpiinit --disable-pardisomkl --without-hsl --without-spral --without-asl \
    --with-precision=double --with-intsize=32 --with-mumps-cflags='-I/usr/include -I/usr/include/mumps_seq' \
    --with-mumps-lflags="${mumps_libraries[*]} -lgfortran" --with-lapack-lflags='-llapack -lblas'
make -j"$jobs"
rm -rf -- "$prefix"  # an incomplete or mixed prefix
make install
