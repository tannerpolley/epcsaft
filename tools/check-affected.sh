#!/usr/bin/env bash
# Source checks and native tests, with additional checks selected by changed paths.
#   check-affected.sh [base]   paths changed since base (default: the merge base with origin/main) plus uncommitted
#   check-affected.sh --all    no Git history and no path selection (source archives, the container check)
#   check-affected.sh --python [base|--all]   editable extension, Python suite, linked-image rules (#58)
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

notebooks=()
for path in "${changed[@]}"; do
    [[ "$path" == analyses/*/notebook.qmd || "$path" == analyses/*/README.md ]] && notebooks+=("$path")
done
((${#notebooks[@]} == 0)) || timed notebook-numbers python3 tools/check-notebook-numbers.py --base "$base_ref" "${notebooks[@]}"

# Setup first: the budget count formats Python with the locked .venv Ruff. Only --python builds the extension.
setup_args=(--native)
[[ "$python_batch" == false ]] || setup_args=()
timed setup bash tools/setup.sh "${setup_args[@]}"
timed readiness bash -e -c '
python3 engine/tools/sync_equation_registry.py --check
python3 tools/diffstat.py --budgets
python3 tools/project-map.py
[[ "$1" == true ]] || python3 tools/tests/test-time-key-solves-gate.py
.venv/bin/python data/tools/validate_packets.py' readiness "$tools_changed"
if [[ -d analyses ]] && grep -Eq '^(analyses/|docs/|engine/docs/|engine/src/|engine/tests/.*\.py$|tools/|ARCHITECTURE\.yaml)' <<<"$paths"; then
    timed analysis-layout python3 tools/check-analysis-layout.py
fi

declarations_affected=false
analysis_checkers='^tools/(check-analysis-declarations\.py|analysis-declarations-excluded\.tsv|check-notebook-numbers\.py|tests/test-analysis-checks\.py)'
if grep -Eq "^(analyses/|data/|engine/|pyproject\.toml$|uv\.lock$|\.codex/)|$analysis_checkers" <<<"$paths"; then
    declarations_affected=true
fi
check_declarations() {
    # With tools changed, tools/tests/test-analysis-checks.py in check_tools runs the full check.
    if [[ -d analyses && "$declarations_affected" == true && "$tools_changed" == false ]]; then
        timed declarations .venv/bin/python tools/check-analysis-declarations.py
    fi
}

check_tools() {
    grep -Eq '^(engine/)?tools/' <<<"$paths" || return 0
    for script in $(grep -ls '^#!/usr/bin/env bash' tools/* engine/tools/*); do bash -n "$script"; done
    if grep -q '^tools/project-map\.py' <<<"$paths"; then python3 tools/project-map.py --self-test; fi
    [[ "$tools_changed" == true ]] || return 0
    timed reuse-self-test .venv/bin/python tools/check-engine-architecture.py --build-dir "$(<build/environment-wheel/meson-build-dir)" --reuse-self-test
    for test in tools/tests/*; do
        [[ -d analyses || "$test" != tools/tests/test-analysis-checks.py ]] || continue
        if [[ "$test" == *.sh ]]; then timed "$test" bash "$test"; else timed "$test" .venv/bin/python "$test"; fi
    done
}

check_declarations
check_tools
while read -r script; do [[ ! -f "$script" ]] || bash -n "$script"; done < <(grep -E '^analyses/.*\.sh$' <<<"$paths")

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
mkdir -p build/test-results
# JUnit goes to a temporary file first, so a reader never sees a partial report.
xml=build/test-results/pytest.xml
if [[ "$python_batch" == true ]]; then
    timed pytest env -C engine ../.venv/bin/python -m pytest -q -m 'not release and not application' --junitxml="../$xml.tmp" || failed=1
    mv "$xml.tmp" "$xml" && python3 tools/report.py --stamp "$xml"
    # Solid equilibrium and actions depend on the Engine, their declarations, and the two parameter packets.
    if [[ "${1:-}" == --all ]] || grep -Eq \
        -e '^engine/(native/|src/|build/subprojects/|meson\.build$|pyproject\.toml$)' \
        -e '^engine/tests/(equilibrium/test_halite_sylvite|native_inputs|packets|conftest)\.py$' \
        -e '^data/packets/(held-2014-strategy2/2|nist-janaf-1998-halite/1)/' \
        -e '^tools/check-affected\.sh$' <<<"$paths"; then
        xml=build/test-results/pytest-halite-sylvite.xml
        timed pytest-halite-sylvite env -C engine ../.venv/bin/python -m pytest -q -m release \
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
        timed pytest-mirabilite-calcite env -C engine ../.venv/bin/python -m pytest -q -m release \
            tests/equilibrium/test_mirabilite_thenardite.py tests/equilibrium/test_calcite.py tests/equilibrium/test_calcite_phreeqc.py \
            --junitxml="../$xml.tmp" || failed=1
        mv "$xml.tmp" "$xml" && python3 tools/report.py --stamp "$xml"
    fi
fi
# Start native test builds after pytest, whose subprocesses need the same Ninja lock to import the editable Engine.
architecture_build="$(<build/environment-wheel/meson-build-dir)"
tools/locked-ninja -C "$architecture_build" pcsaft_superancillary_table.hpp
(
    default_status=0
    timed native-default bash engine/tools/run-native-tests.sh || default_status=$?
    if [[ "$python_batch" == true && -f build/test-results/native.xml ]]; then
        cp build/test-results/native.xml build/test-results/native-default.xml
    fi
    ((${#slow_tests[@]} == 0)) || timed native-slow bash engine/tools/run-native-tests.sh "${slow_tests[@]}"
    exit "$default_status"
) &
native_pid=$!

timed ruff env -C engine ../.venv/bin/ruff check src tests || failed=1
timed mypy env -C engine ../.venv/bin/mypy || failed=1
architecture_args=(--build-dir "$architecture_build")
[[ "$python_batch" == false ]] || architecture_args+=(--linked)
timed engine-architecture .venv/bin/python tools/check-engine-architecture.py "${architecture_args[@]}" || failed=1
wait "$native_pid" || failed=1
((failed == 0)) || exit 1

if [[ "${1:-}" == --all ]]; then
    echo "native gate passed; other gates and when they run: docs/agents/workflow.md \"Gates\""
    exit 0
fi
echo "native gate passed (base $base_ref)"
echo 'All merge gates and their owners: docs/agents/workflow.md "Gates"'
