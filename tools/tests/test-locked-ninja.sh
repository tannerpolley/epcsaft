#!/usr/bin/env bash
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
root="$(mktemp -d)"
trap 'rm -rf -- "$root"' EXIT
mkdir -p "$root/tools" "$root/bin" "$root/.venv/bin" "$root/symlinks"
cp "$repo/tools/"{build-engine.sh,build-jobs,locked-ninja} "$root/tools/"
ninja="$root/tools/locked-ninja"
lock="$root/build/engine-meson/ninja.lock"
ln -s "$(command -v python3)" "$root/.venv/bin/python"

export EPCSAFT_BUILD_JOBS=3
expected="$("$root/tools/build-jobs")"
original_path="$PATH"
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
printf '%s\n' "$@"
STUB
chmod +x "$root/bin/ninja"
export PATH="$root/bin:$PATH"

check_args() {
    local stream=$1
    shift
    local command=$1
    shift
    local -a expected_args=()
    while [[ "$1" != '::' ]]; do expected_args+=("$1"); shift; done
    shift
    timeout 5 "$command" "$@" >"$root/stdout" 2>"$root/stderr"
    diff -u <(printf '%s\n' "${expected_args[@]}") "$root/$stream"
    if [[ "$stream" == stdout ]]; then
        [[ ! -s "$root/stderr" ]]
    else
        [[ ! -s "$root/stdout" ]]
    fi
}

check_args stderr "$ninja" -j "$expected" target :: target
[[ -f "$lock" ]]
for jobs in 99 0; do
    check_args stderr "$ninja" -j "$expected" target :: -j "$jobs" target
    check_args stderr "$ninja" "-j$expected" target :: "-j$jobs" target
done
# Deterministic cap > 1 ensures smaller explicit -j preservation is always tested, even on constrained hosts.
det="$root/det-checkout"
mkdir -p "$det/tools"
cp "$ninja" "$det/tools/locked-ninja"
printf '#!/usr/bin/env bash\necho 3\n' > "$det/tools/build-jobs"
chmod +x "$det/tools/build-jobs"
check_args stderr "$det/tools/locked-ninja" -j 1 target :: -j 1 target
check_args stderr "$det/tools/locked-ninja" -j 3 target :: -j 99 target
check_args stderr "$ninja" -j "$expected" -C '-n' -f '-j99' -d list -k 1 -l 2 -w dupbuild=warn -- -j99 '-t deps' \
    :: -C '-n' -f '-j99' -d list -k 1 -l 2 -w dupbuild=warn -- -j99 '-t deps'
check_args stderr "$ninja" "-vj$expected" "-j$expected" target :: -vj+099 -j-0 target
check_args stderr "$ninja" -j invalid target :: -j invalid target
check_args stderr "$ninja" -j -1 target :: -j -4294967296 target
check_args stderr "$ninja" -j :: -j
check_args stdout "$ninja" -n target :: -n target
check_args stdout "$ninja" -t deps :: -t deps
check_args stdout "$ninja" -tdeps -j99 :: -tdeps -j99
for query in --version --help -h --dry-run; do
    check_args stdout "$ninja" "$query" :: "$query"
done

# Fail at build-jobs, immediately after shim installation and before dependency setup.
if EPCSAFT_BUILD_JOBS=0 bash "$root/tools/build-engine.sh" --native 2>"$root/setup-error"; then
    exit 1
fi
diff -u <(printf '%s\n' 'EPCSAFT_BUILD_JOBS must be a positive integer') "$root/setup-error"
shim="$root/.venv/bin/ninja"
[[ -x "$shim" && "$(sed -n '2p' "$shim")" == '# epcsaft-ninja-shim' ]]
ln -s "$ninja" "$root/symlinks/ninja"
# Two different checkouts' locked-ninja symlinks on PATH must never ping-pong.
other="$root/other-checkout"
mkdir -p "$other/tools" "$other/.venv/bin"
cp "$ninja" "$other/tools/locked-ninja"
ln -s "$other/tools/locked-ninja" "$other/.venv/bin/ninja"
PATH="$root/.venv/bin:$other/.venv/bin:$root/symlinks:$PATH" check_args stderr ninja "-j$expected" target :: -j99 target
PATH="$root/.venv/bin:$other/.venv/bin:$root/symlinks:$PATH" check_args stdout ninja --version :: --version
echo 'Ninja argument, output, and shim checks passed'

# Keep the lock and same-checkout re-entrancy checks against real Ninja.
export PATH="$original_path"
set +e
flock "$lock" env EPCSAFT_NINJA_LOCKED=/another-checkout timeout 1 "$ninja" --version
status=$?
set -e
[[ $status == 124 ]]
flock "$lock" env EPCSAFT_NINJA_LOCKED="$root" timeout 1 "$ninja" --version
echo 'Ninja lock and re-entrancy checks passed'
