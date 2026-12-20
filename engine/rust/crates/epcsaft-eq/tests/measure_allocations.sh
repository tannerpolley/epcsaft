#!/usr/bin/env bash
# Run from the epcsaft-eq crate. Subtract identical test harness and fixture
# setup, measuring 100 more complete operations in the second process.
set -euo pipefail
binaries=$(cargo test -j 4 --lib --test math_simplex --no-run --message-format=json |
    jq -r 'select(.executable != null) | [.target.name,.executable] | @tsv')
binary() { awk -v name="$1" '$1 == name {print $2}' <<< "$binaries"; }
allocations() {
    EQ_REPEATS=$1 valgrind --leak-check=no --error-exitcode=1 "$2" --ignored --exact "$3" --nocapture 2>&1 |
        awk '/total heap usage:/ {gsub(",", "", $5); print $5; found=1} !/^==/ {print > "/dev/stderr"} /test result: ok. 1 passed/ {passed=1} END {exit !(found && passed)}'
}
measure() {
    local start end
    start=$(allocations 1 "$1" "$2")
    end=$(allocations 101 "$1" "$2")
    echo "$2: $(((end-start+50)/100)) allocations per operation"
}
lib=$(binary epcsaft_eq)
"$lib" --ignored --exact nlp::options::tests::measure_application_setup --nocapture
measure "$(binary math_simplex)" measure_simplex
measure "$lib" rows::classification::tests::measure_row_jacobian

echo "Fresh kernel storage"
EQ_FRESH=1 measure "$lib" rows::classification::tests::measure_kernel_at
echo "Reused kernel storage"
measure "$lib" rows::classification::tests::measure_kernel_at
