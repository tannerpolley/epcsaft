#!/usr/bin/env bash
# Source checks and native tests, with additional checks selected by changed paths.
#   check-affected.sh [base]   paths changed since base (default: the merge base with origin/main) plus uncommitted
#   check-affected.sh --all    no Git history and no path selection (source archives, the container check)
#   check-affected.sh --python [base|--all]   editable extension, Python suite, linked-image rules (#58)
# Passing steps print one line (tools/quiet); EPCSAFT_VERBOSE=1 streams all output. Changed native files get a
# Clang 18 syntax check first (EPCSAFT_SKIP_CLANG_SYNTAX=1 skips it).
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo_root"
# The report reads whatever records exist, pass or fail; it never changes this gate's status.
trap 'python3 tools/report.py || true' EXIT

# Runs one step and prints its elapsed time, keeping the step's exit status.
timed() {
    local name="$1" start="$EPOCHREALTIME" status=0
    shift
    "$@" || status=$?
    awk -v n="$name" -v s="$start" -v e="$EPOCHREALTIME" 'BEGIN { printf "[%s: %.1f s]\n", n, e - s }'
    return "$status"
}

python_batch=false
[[ "${1:-}" != --python ]] || { python_batch=true; shift; }
changed=() owners=""
if [[ "${1:-}" == --all ]]; then
    echo "check-affected: all fast checks, no path selection"
else
    base_ref="${1:-$(git merge-base origin/main HEAD 2>/dev/null || git merge-base main HEAD 2>/dev/null || true)}"
    if ! git rev-parse --verify "$base_ref" >/dev/null 2>&1; then
        [[ -z "${1:-}" ]] || { echo "check-affected: base '$1' does not resolve to a commit" >&2; exit 2; }
        base_ref="HEAD"
    fi
    echo "check-affected base: $base_ref ($(git rev-parse --short "$base_ref"))"
    mapfile -t changed < <(
        {
            git diff --name-only --no-renames "$base_ref"...HEAD
            git diff --name-only
            git diff --cached --name-only
            git ls-files --others --exclude-standard
        } | sort -u
    )
    # Layer owners from ARCHITECTURE.yaml.
    owners="$(printf '%s\n' "${changed[@]}" | PYTHONPATH=tools python3 -c '
import importlib, sys
m = importlib.import_module("project-map")
rules = m.declaration()["rules"]
print(*{m.resolve(p, rules)[0] for p in sys.stdin.read().splitlines() if p})')"
fi
paths="$(printf '%s\n' "${changed[@]}")"
# A tools/ change runs every tools/tests/* script once, in check_tools; the steps that also cover one skip it.
tools_changed=false
grep -q '^tools/' <<<"$paths" && tools_changed=true
reuse=false
reuse_inputs='^engine/(native/|build/subprojects/)|(^|/)meson(\.build|\.options|_options\.txt)$|^tools/(check-engine-architecture\.py|native_(reuse|exports)\.py|native-reuse-classifications(\.tsv|/.*\.tsv))$'
if [[ "${EPCSAFT_SKIP_NATIVE_REUSE:-}" != 1 ]] && { [[ "${1:-}" == --all ]] || grep -Eq "$reuse_inputs" <<<"$paths"; }; then
    reuse=true
fi

timed versions python3 tools/check-release-versions.py
[[ ! -f AGENTS.md ]] || timed agent-docs python3 tools/check-agent-docs.py

# Only --python builds the extension.
setup_args=(--native)
[[ "$python_batch" == false ]] || setup_args=()
timed setup tools/quiet "" bash tools/setup.sh "${setup_args[@]}"
timed readiness tools/quiet "" bash -e -c '
[[ "${EPCSAFT_REGISTRY_CHECKED:-}" == 1 ]] || python3 engine/tools/sync_equation_registry.py --check
# Owner paused the code-budget gate in #464. Run python3 tools/diffstat.py --budgets manually.
python3 tools/project-map.py
[[ "$1" == true ]] || python3 tools/tests/test-time-key-solves-gate.py
.venv/bin/python data/tools/validate_packets.py' readiness "$tools_changed"
check_tools() {
    grep -Eq '^(engine/)?tools/' <<<"$paths" || return 0
    for script in $(grep -ls '^#!/usr/bin/env bash' tools/* engine/tools/*); do bash -n "$script"; done
    if grep -q '^tools/project-map\.py' <<<"$paths"; then python3 tools/project-map.py --self-test; fi
    [[ "$tools_changed" == true ]] || return 0
    if [[ "$reuse" == true ]]; then
        timed reuse-self-test tools/quiet "" .venv/bin/python tools/check-engine-architecture.py --build-dir "$(<build/environment-wheel/meson-build-dir)" --reuse-self-test
    fi
    timed tool-pytest tools/quiet tool-pytest .venv/bin/python -m pytest -q tools/tests/
    for test in tools/tests/test-*.py tools/tests/*.sh; do
        if [[ "$test" == *.sh ]]; then timed "$test" tools/quiet "" bash "$test"
        else timed "$test" tools/quiet "" .venv/bin/python "$test"; fi
    done
}

check_tools

slow_tests=()
if grep -Eq '^engine/(native/|tests/native/|build/subprojects/|meson\.build)' <<<"$paths"; then
    # The slow solved-state programs run when their layer or any layer below it changes:
    # a property or EOS change moves every solved state.
    # A program's *_checks_shared.hpp reaches only that program, so the header rules skip the others'.
    if [[ " $owners " =~ \ engine\.(core|contributions|properties|equilibrium)\  ]] \
        || grep -Eq '^engine/tests/native/((equilibrium|boundary)_|.*\.hpp$)' <<<"$(grep -Ev '/(properties|regression)_checks_shared\.hpp$' <<<"$paths")"; then
        slow_tests+=('equilibrium/Automatic*' boundary)
    fi
    if [[ " $owners " =~ \ engine\.(core|contributions|properties|equilibrium|regression)\  ]] \
        || grep -Eq '^engine/tests/native/(regression_|.*\.hpp$)' <<<"$(grep -Ev '/(equilibrium|properties)_checks_shared\.hpp$' <<<"$paths")"; then
        slow_tests+=(regression_fit 'regression/Automatic_fast/*')
    fi
fi

failed=0
if [[ "${1:-}" == --all ]] || grep -Eq \
    -e '^\.github/actions/rust-env/' \
    -e '^engine/(rust/|native/|tests/native/|build/subprojects/|meson\.(build|options)$)' \
    -e '^(ARCHITECTURE\.yaml|tools/check-(rust|affected)\.sh|tools/check-engine-architecture\.py|\.github/workflows/ci\.yml)$' <<<"$paths"; then
    if [[ "${EPCSAFT_SKIP_RUST:-}" != 1 ]]; then
        timed rust bash tools/check-rust.sh || failed=1
    fi
fi
mkdir -p build/test-results
# JUnit goes to a temporary file first, so a reader never sees a partial report.
xml=build/test-results/pytest.xml
if [[ "$python_batch" == true ]]; then
    pytest_jobs="$(tools/build-jobs)"
    if ((pytest_jobs > 4)); then
        pytest_jobs=4
    fi
    if [[ -n "${EPCSAFT_PYTEST_JOBS+x}" ]]; then
        if [[ ! "$EPCSAFT_PYTEST_JOBS" =~ ^[1-9][0-9]*$ ]]; then
            echo "EPCSAFT_PYTEST_JOBS must be a positive integer (got '$EPCSAFT_PYTEST_JOBS')" >&2
            exit 2
        fi
        if ((EPCSAFT_PYTEST_JOBS < pytest_jobs)); then
            pytest_jobs="$EPCSAFT_PYTEST_JOBS"
        fi
    fi
    pytest_env=() pytest_args=()
    if ((pytest_jobs > 1)) && .venv/bin/python -c 'import xdist' 2>/dev/null; then
        pytest_env=(OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1)
        pytest_args=(-n "$pytest_jobs" --dist loadscope)
    fi
    timed pytest tools/quiet pytest env -C engine "${pytest_env[@]}" ../.venv/bin/python -m pytest "${pytest_args[@]}" \
        -q -m 'not release and not application' --junitxml="../$xml.tmp" || failed=1
    mv "$xml.tmp" "$xml" && python3 tools/report.py --stamp "$xml"
    # Solid equilibrium and actions depend on the Engine, their declarations, and the two parameter packets.
    if [[ "${1:-}" == --all ]] || grep -Eq \
        -e '^engine/(native/|src/|build/subprojects/|meson\.build$|pyproject\.toml$)' \
        -e '^engine/tests/(equilibrium/test_halite_sylvite|native_inputs|packets|conftest)\.py$' \
        -e '^data/packets/(held-2014-strategy2/2|nist-janaf-1998-halite/1)/' \
        -e '^tools/check-affected\.sh$' <<<"$paths"; then
        xml=build/test-results/pytest-halite-sylvite.xml
        timed pytest-halite-sylvite tools/quiet pytest-halite-sylvite \
            env -C engine "${pytest_env[@]}" ../.venv/bin/python -m pytest "${pytest_args[@]}" -q -m release \
            tests/equilibrium/test_halite_sylvite.py --junitxml="../$xml.tmp" || failed=1
        mv "$xml.tmp" "$xml" && python3 tools/report.py --stamp "$xml"
    fi
    # The committed native fixture is generated from these inputs through the extension built here (#62).
    if grep -Eq '^(tools/fixtures/mea-f1(-identity)?\.json(\.gz)?|engine/src/epcsaft/parameters\.py|engine/tests/native/fixtures/mea_capped_addition\.(py|inc))$' <<<"$paths" || [[ "${1:-}" == --all ]]; then
        timed mea-fixture-drift bash -c '.venv/bin/python engine/tests/native/fixtures/mea_capped_addition.py \
            "$(.venv/bin/python -c "import epcsaft._core as c; print(c.__file__)")" build/mea_capped_addition.inc &&
            cmp build/mea_capped_addition.inc engine/tests/native/fixtures/mea_capped_addition.inc' || failed=1
    fi
    # The hydrate and calcite identities and actions depend on these Engine paths and inputs.
    if [[ "${1:-}" == --all ]] || grep -Eq \
        -e '^engine/(native/|src/|build/subprojects/|meson\.build$|pyproject\.toml$)' \
        -e '^engine/tests/(equilibrium/(test_mirabilite_thenardite|test_calcite(_phreeqc)?|pitzer|phreeqc_solid_liquid)|native_inputs|packets|conftest)\.py$' \
        -e '^engine/tests/equilibrium/phreeqc_solid_liquid\.csv$' \
        -e '^data/packets/(held-cameretti-sadowski-2008/4|held-2014-strategy2/2|mea-co2-h2o-nine-species-estimation/5|nist-janaf-1998-halite/1)/' \
        -e '^tools/check-affected\.sh$' <<<"$paths"; then
        xml=build/test-results/pytest-mirabilite-calcite.xml
        timed pytest-mirabilite-calcite tools/quiet pytest-mirabilite-calcite \
            env -C engine "${pytest_env[@]}" ../.venv/bin/python -m pytest "${pytest_args[@]}" -q -m release \
            tests/equilibrium/test_mirabilite_thenardite.py tests/equilibrium/test_calcite.py tests/equilibrium/test_calcite_phreeqc.py \
            --junitxml="../$xml.tmp" || failed=1
        mv "$xml.tmp" "$xml" && python3 tools/report.py --stamp "$xml"
    fi
fi
architecture_build="$(<build/environment-wheel/meson-build-dir)"
tools/quiet "" tools/locked-ninja -C "$architecture_build" pcsaft_superancillary_table.hpp
# After the Ninja step above, which regenerates compile_commands.json and the header the units include.
if grep -Eq '^engine/(native|tests/native)/.*\.(cpp|hpp|h)$' <<<"$paths"; then
    timed clang-syntax python3 tools/check-clang-syntax.py "$architecture_build" --base "$base_ref" "${changed[@]}" || failed=1
fi
architecture_args=(--build-dir "$architecture_build")
if [[ "$python_batch" == true ]]; then
    # Finish all editable imports before native tests acquire the shared Ninja lock.
    timed engine-architecture-stub .venv/bin/python tools/check-engine-architecture.py --linked-stub-only || failed=1
    architecture_args+=(--linked-images)
fi
[[ "$reuse" == true ]] || architecture_args+=(--skip-reuse)
(
    default_status=0
    timed native-default bash engine/tools/run-native-tests.sh || default_status=$?
    if [[ "$python_batch" == true && -f build/test-results/native.xml ]]; then
        cp build/test-results/native.xml build/test-results/native-default.xml
    fi
    ((${#slow_tests[@]} == 0)) || timed native-slow bash engine/tools/run-native-tests.sh --exclude-default "${slow_tests[@]}"
    exit "$default_status"
) &
native_pid=$!

timed ruff env -C engine ../.venv/bin/ruff check src tests || failed=1
timed mypy env -C engine ../.venv/bin/mypy || failed=1
timed engine-architecture .venv/bin/python tools/check-engine-architecture.py "${architecture_args[@]}" || failed=1
wait "$native_pid" || failed=1
((failed == 0)) || exit 1

if [[ "${1:-}" == --all ]]; then
    echo "native gate passed; other gates and when they run: docs/agents/workflow.md \"Gates\""
    exit 0
fi
echo "native gate passed (base $base_ref)"
echo 'All merge gates and their owners: docs/agents/workflow.md "Gates"'
