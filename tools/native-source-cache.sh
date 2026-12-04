# Shared setup for the pinned Ceres and MUMPS builders. The license is installed last.
key="$({
    cat "$0" "${BASH_SOURCE[0]}"
    for compiler in "${CC:-cc}" "${CXX:-c++}" "${FC:-gfortran}"; do
        read -ra command <<<"$compiler"
        "${command[@]}" --version
        printf '%s\n' "$compiler"
    done
    printf '%s\n' "${CFLAGS-}" "${CPPFLAGS-}" "${CXXFLAGS-}" "${FCFLAGS-}" "${LDFLAGS-}"
} | sha256sum | cut -c1-16)"
prefix="${XDG_CACHE_HOME:-$HOME/.cache}/epcsaft/$name-$version-$key"
mkdir -p "$(dirname "$prefix")"
exec {lock}>"$prefix.lock"
flock "$lock"
printf '%s\n' "$prefix"
[[ ! -s "$prefix/share/licenses/$name/LICENSE" ]] || exit 0
exec >&2
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
curl -fsSL --retry 3 "$url" -o source.tar.gz
echo "$digest  source.tar.gz" | sha256sum --check
tar -xzf source.tar.gz --strip-components=1
