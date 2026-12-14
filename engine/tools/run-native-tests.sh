#!/usr/bin/env bash
set -euo pipefail
# Meson otherwise fills fresh heap with a random byte, which doubles native test time (#428).
export MALLOC_PERTURB_="${MALLOC_PERTURB_:-0}"

engine_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
workspace_root="$(dirname "$engine_root")"
cd "$workspace_root"
# Meson regeneration finds python3 on PATH; it needs the .venv one with nanobind.
export PATH="$PWD/.venv/bin:$PATH" NINJA="$PWD/tools/locked-ninja"
[[ -f build/environment-wheel/meson-build-dir ]] || tools/quiet "" bash tools/setup.sh --native
build_dir="$(<build/environment-wheel/meson-build-dir)"
# Refresh the test list before looking up newly registered programs.
tools/quiet "" "$NINJA" -C "$build_dir" build.ninja
default_tests=(contributions 'properties/*' diagnostics specification surface_example regression
    equilibrium/Automatic_fast/mdea-bubble-source-iterate)
excluded=()
if [[ "${1:-}" == --exclude-default ]]; then
    excluded=("${default_tests[@]}")
    shift
fi
tests=("$@")
if ((${#tests[@]} == 0)); then
    tests=("${default_tests[@]}")
fi
# Test programs are not built by default (#319); compile only the ones the selected tests run.
selection="$(.venv/bin/meson introspect "$build_dir" --tests | .venv/bin/python -c '
import fnmatch, json, os, sys
tests = json.load(sys.stdin)
end = 2 + int(sys.argv[1])
patterns, excluded = sys.argv[2:end], sys.argv[end:]
names = [test["name"] for test in tests]
if missing := [pattern for pattern in patterns if not fnmatch.filter(names, pattern)]:
    sys.exit("no Meson test matches: " + " ".join(missing))
selected = {name for pattern in patterns for name in fnmatch.filter(names, pattern)}
selected.difference_update(name for pattern in excluded for name in fnmatch.filter(names, pattern))
if not selected:
    sys.exit("no Meson tests remain after excluding default tests")
print(*sorted({os.path.basename(test["cmd"][0]) for test in tests if test["name"] in selected}))
print(*(name for name in names if name in selected), sep="\n")
' "${#tests[@]}" "${tests[@]}" "${excluded[@]}")" || exit 2
read -r -a programs <<<"$selection"
mapfile -t tests <<<"${selection#*$'\n'}"
tools/quiet "native compile" .venv/bin/meson compile -C "$build_dir" "${programs[@]}"
set +e
logbase="testlog-${BASHPID}-$(date +%s%N)"
.venv/bin/meson test -C "$build_dir" "${tests[@]}" --num-processes "$(tools/build-jobs 512)" \
    --timeout-multiplier 4 --quiet --print-errorlogs --no-rebuild --logbase "$logbase"
meson_status=$?
set -e
mkdir -p build/test-results
report="$(mktemp build/test-results/native.xml.XXXXXX)"
meson_report="$build_dir/meson-logs/${logbase}.junit.xml"
if [[ -f "$meson_report" ]]; then
    cp "$meson_report" "$report"
else
    cat >"$report" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<testsuites tests="1" errors="1" failures="0" skipped="0"><testsuite name="native" tests="1" errors="1"><testcase name="meson invocation"><error message="Meson did not produce a JUnit report for this invocation"/></testcase></testsuite></testsuites>
EOF
fi
mv "$report" build/test-results/native.xml
python3 tools/report.py --stamp build/test-results/native.xml
rm -f "$build_dir/meson-logs/${logbase}."*
exit "$meson_status"
