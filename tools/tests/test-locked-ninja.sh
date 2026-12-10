#!/usr/bin/env bash
set -euo pipefail
unset EPCSAFT_GLOBAL_NINJA_LOCK AGENT_NINJA_HOST_LOCKED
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
check_args stderr "$ninja" -j "$expected" -t clean :: -t clean
check_args stderr "$ninja" -j "$expected" -tclean :: -tclean
check_args stderr "$ninja" -j "$expected" -t cleandead --version :: -t cleandead --version
check_args stderr "$ninja" -j "$expected" -n -t restat :: -n -t restat
check_args stderr "$ninja" -j "$expected" --dry-run -t restat :: --dry-run -t restat
check_args stderr "$ninja" -j "$expected" -t clean -j 99 :: -t clean -j 99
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

# Synchronize on lock contention and build entry so the two invocations overlap regardless of scheduling.
export EPCSAFT_GLOBAL_NINJA_LOCK="$root/host/ninja.lock"
export LOCK_TEST_ROOT="$root" REAL_FLOCK="$(command -v flock)"
mkfifo "$root/events" "$root/release"
exec 3<>"$root/events" 4<>"$root/release"
cat > "$root/bin/flock" <<'STUB'
#!/usr/bin/env bash
set -eu
if [[ "${LOCK_TEST_CONTENDER:-}" == 1 && "$1" == -o && "$2" == -- && "$3" == "$EPCSAFT_GLOBAL_NINJA_LOCK" ]]; then
    if "$REAL_FLOCK" -n -E 42 -- "$3" true; then
        exit 1
    else
        [[ $? == 42 ]]
    fi
    printf 'contended\n' >&3
fi
exec "$REAL_FLOCK" "$@"
STUB
cat > "$det/tools/build-jobs" <<'STUB'
#!/usr/bin/env bash
set -eu
[[ "${AGENT_NINJA_HOST_LOCKED:-}" == 1 ]]
if "$REAL_FLOCK" -n -E 42 -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true; then
    exit 1
else
    [[ $? == 42 ]]
fi
echo 3
STUB
cp "$det/tools/build-jobs" "$other/tools/build-jobs"
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
set -eu
case "${!#}" in
    first)
        printf 'first started\n' >> "$LOCK_TEST_ROOT/build-order"
        "$CCACHE_BASEDIR/tools/locked-ninja" nested
        printf 'holding\n' >&3
        read -r -t 10 -u 4 release
        printf 'first finished\n' >> "$LOCK_TEST_ROOT/build-order"
        ;;
    nested|second) printf '%s\n' "${!#}" >> "$LOCK_TEST_ROOT/build-order" ;;
    *) printf '%s\n' "$@" ;;
esac
STUB
chmod +x "$root/bin/flock"
export PATH="$root/bin:$original_path"
timeout 15 "$det/tools/locked-ninja" first &
first_pid=$!
read -r -t 5 -u 3 state
[[ "$state" == holding ]]
LOCK_TEST_CONTENDER=1 timeout 15 "$other/tools/locked-ninja" second &
second_pid=$!
read -r -t 5 -u 3 state
[[ "$state" == contended ]]
check_args stdout "$other/tools/locked-ninja" --version :: --version
check_args stdout "$other/tools/locked-ninja" -n target :: -n target
printf 'release\n' >&4
wait "$first_pid"
wait "$second_pid"
diff -u <(printf '%s\n' 'first started' nested 'first finished' second) "$root/build-order"
echo 'Ninja cross-checkout serialization, query bypass, and nested build checks passed'
