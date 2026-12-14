#!/usr/bin/env bash
set -euo pipefail
unset EPCSAFT_GLOBAL_NINJA_LOCK AGENT_NINJA_HOST_LOCKED EPCSAFT_LOCKED_BUILD_JOBS MESONPY_EDITABLE_SKIP
unset CCACHE_BASEDIR CCACHE_NOHASHDIR CCACHE_COMPILERCHECK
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

# The host-lock holder replaces the EPCSAFT_BUILD_JOBS maximum; CPUs and memory still bound it.
# A 1 MiB allowance leaves AGENT_HEAVY_CORES as the only hardware bound.
check_jobs() {
    local want=$1
    shift
    [[ "$(env AGENT_HEAVY_CORES=64 EPCSAFT_BUILD_JOBS=4 "$@" "$root/tools/build-jobs" 1)" == "$want" ]]
}
check_jobs 4
check_jobs 4 EPCSAFT_LOCKED_BUILD_JOBS=24
check_jobs 16 AGENT_NINJA_HOST_LOCKED=1
check_jobs 24 AGENT_NINJA_HOST_LOCKED=1 EPCSAFT_LOCKED_BUILD_JOBS=24
check_jobs 64 AGENT_NINJA_HOST_LOCKED=1 EPCSAFT_LOCKED_BUILD_JOBS=100
check_jobs 2 AGENT_NINJA_HOST_LOCKED=1 AGENT_HEAVY_CORES=2
[[ "$(AGENT_NINJA_HOST_LOCKED=1 "$root/tools/build-jobs" 1000000000)" == 1 ]]
set +e
EPCSAFT_LOCKED_BUILD_JOBS=0 "$root/tools/build-jobs" 2>"$root/jobs-error"
status=$?
set -e
[[ $status == 2 ]]
diff -u <(printf '%s\n' 'EPCSAFT_LOCKED_BUILD_JOBS must be a positive integer') "$root/jobs-error"
echo 'Locked and unlocked job-count checks passed'

# ccache settings for cross-worktree hits; a caller's base directory wins.
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
printf '%s\n' "${CCACHE_BASEDIR-}" "${CCACHE_NOHASHDIR-}" "${CCACHE_COMPILERCHECK-}"
STUB
PATH="$root/bin:$original_path" check_args stderr "$ninja" "$root" 1 content :: target
PATH="$root/bin:$original_path" CCACHE_BASEDIR=/caller/tree check_args stderr "$ninja" /caller/tree 1 content :: target
echo 'Ninja ccache environment checks passed'

# An import-time rebuild with nothing to do takes no lock and prints nothing; one with work builds.
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
if [[ "$1" == -n ]]; then echo "${DRY_RUN:-ninja: no work to do.}"; else printf '%s\n' "$@"; fi
STUB
out="$(flock "$lock" env PATH="$root/bin:$original_path" MESONPY_EDITABLE_SKIP=/build timeout 5 "$ninja" 2>&1)"
[[ -z "$out" ]]
PATH="$root/bin:$original_path" MESONPY_EDITABLE_SKIP=/build DRY_RUN='[1/1] c++' \
    check_args stderr "$ninja" -j "$expected" target :: target
echo 'Ninja no-op import rebuild checks passed'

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
if [[ "${LOCK_TEST_CONTENDER:-}" == 1 && "$1" == -F && "$2" == -- && "$3" == "$EPCSAFT_GLOBAL_NINJA_LOCK" ]]; then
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

# Cancellation checks: SIGTERM while Ninja is running keeps both locks held until Ninja exits,
# SIGINT reaches Ninja directly in both modes, and exit codes / closed stdin are preserved.
mkfifo "$root/sig-ready" "$root/sig-release"
exec 5<>"$root/sig-ready" 6<>"$root/sig-release"
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
set -eu
case "${!#}" in
    hold-term)
        trap '' TERM
        printf 'ready\n' >&5
        read -r -t 10 -u 6 _
        ;;
    wait-int)
        sleep 10 &
        bg=$!
        trap 'kill "$bg" 2>/dev/null || true; wait "$bg" 2>/dev/null || true; exit 130' INT
        printf 'ready\n' >&5
        wait "$bg"
        ;;
    exit-127)
        exit 127
        ;;
    *) printf '%s\n' "$@" ;;
esac
STUB
# 1) With host lock enabled: SIGTERM keeps host and checkout locks held until Ninja exits.
"$det/tools/locked-ninja" hold-term 2>/dev/null &
sig_pid=$!
read -r -t 5 -u 5 state
[[ "$state" == ready ]]
kill -TERM "$sig_pid"
sleep 0.2
if "$REAL_FLOCK" -n -E 42 -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true; then
    echo "Host lock released while Ninja was still running after SIGTERM" >&2
    exit 1
else
    [[ $? == 42 ]]
fi
printf 'go\n' >&6
wait "$sig_pid"
"$REAL_FLOCK" -n -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true

# 2) With host lock disabled: SIGTERM keeps checkout lock held until Ninja exits.
env -u EPCSAFT_GLOBAL_NINJA_LOCK "$ninja" hold-term 2>/dev/null &
sig_pid=$!
read -r -t 5 -u 5 state
[[ "$state" == ready ]]
kill -TERM "$sig_pid"
sleep 0.2
if "$REAL_FLOCK" -n -E 42 -- "$lock" true; then
    echo "Checkout lock released while Ninja was still running after SIGTERM" >&2
    exit 1
else
    [[ $? == 42 ]]
fi
printf 'go\n' >&6
wait "$sig_pid"
"$REAL_FLOCK" -n -- "$lock" true

# 3) SIGINT reaches Ninja promptly with host lock enabled (restore default INT from test's &).
env --default-signal=INT "$det/tools/locked-ninja" wait-int 2>/dev/null &
sig_pid=$!
read -r -t 5 -u 5 state
[[ "$state" == ready ]]
kill -INT "$sig_pid"
set +e
wait "$sig_pid"
sig_rc=$?
set -e
[[ "$sig_rc" == 130 ]]
"$REAL_FLOCK" -n -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true

# 4) Exact exit status 127 and closed-stdin lock retention (fd 0 must never receive the lock FD).
set +e
"$det/tools/locked-ninja" exit-127 <&- 2>/dev/null
rc127=$?
set -e
[[ "$rc127" == 127 ]]
# With stdin closed, redirect fd 0 to /dev/null inside Ninja (mirroring real Ninja job spawning)
# and confirm the host lock stays held.
cat > "$root/bin/ninja" <<'STUB'
#!/usr/bin/env bash
set -eu
exec </dev/null
trap '' TERM
printf 'ready\n' >&5
read -r -t 10 -u 6 _
STUB
"$det/tools/locked-ninja" hold-closed-stdin <&- 2>/dev/null &
sig_pid=$!
read -r -t 5 -u 5 state
[[ "$state" == ready ]]
if "$REAL_FLOCK" -n -E 42 -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true; then
    echo "Host lock was opened on fd 0 and lost when Ninja replaced stdin with /dev/null" >&2
    exit 1
else
    [[ $? == 42 ]]
fi
printf 'go\n' >&6
wait "$sig_pid"
"$REAL_FLOCK" -n -- "$EPCSAFT_GLOBAL_NINJA_LOCK" true
echo 'Ninja cancellation serialization, SIGINT forwarding, closed-stdin, and exit-status checks passed'
