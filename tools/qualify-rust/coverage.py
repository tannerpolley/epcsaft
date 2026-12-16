"""Freeze incumbent JSON rows or compare a candidate by platform, suite stem and full parameterized id."""

import argparse
import json
from pathlib import Path

NATIVE = {
    "regression_association_site_checks",
    "regression_bootstrap_checks",
    "regression_capped_addition_checks",
    "regression_checks",
    "regression_design_checks",
    "regression_f1_j1_checks",
    "regression_global_checks",
    "regression_j2_inventory_checks",
    "regression_loss_prior_checks",
    "regression_measurement_checks",
    "regression_observation_kinds_checks",
    "regression_pareto_checks",
    "regression_profile_checks",
    "regression_reaction_checks",
    "regression_reuse_checks",
    "regression_stability_checks",
}
PYTHON = {
    "test_bootstrap",
    "test_bulk_relative_permittivity",
    "test_dense_affine",
    "test_design",
    "test_fit",
    "test_global_fit",
    "test_loss_prior",
    "test_measurements",
    "test_multipole_coordinates",
    "test_neutral_saturation_fit",
    "test_observation_kinds",
    "test_pareto",
    "test_permittivity_coordinates",
    "test_polar_coordinates",
    "test_profile",
    "test_reaction_constants",
    "test_reactive_lle",
    "test_stability",
    "test_temperature_laws",
    "test_thermoml",
    "test_worker_processes",
}
# Only these tests disappear. Other cases retain their logical IDs with backend-neutral assertions.
RETIRED = {
    "test_linear_solvers": {
        "test_automatic_small_equilibrium_is_dense",
        "test_small_equilibrium_options_file",
        "test_linear_solver",
        "test_unavailable_linear_solver",
        "test_relative_library_path_tracks_working_directory",
    },
    "test_equilibrium_concurrency": {
        "test_sparse_initialize_preserves_log_until_lock_acquired[trace]",
        "test_sparse_initialize_preserves_log_until_lock_acquired[options-file]",
    },
    "test_asl_equilibrium_record": {"test_sparse_asl_and_python_share_attempt_guard"},
}
REPLACED = {
    "test_problem": {
        "test_ipopt_initialization_or_fatal_return_publishes_no_state",
        "test_incidental_ipopt_options_preserve_equilibrium_state",
    },
    "test_mea_a7_vanished_liquid": {"test_a7_seeded_optimizer_error"},
}
Key = tuple[str, str, str]
Row = dict[str, str]


def index(rows: list[Row]) -> dict[Key, Row]:
    result = {}
    for row in rows:
        key = (row["platform"], row["suite"], row["id"])
        if (
            not all(key)
            or key in result
            or row["status"] not in ("pass", "skip", "fail", "refusal")
        ):
            raise ValueError(f"invalid or duplicate test {key}")
        result[key] = row
    if not result:
        raise ValueError("empty test inventory")
    return result


def freeze(rows: list[Row]) -> dict[Key, Row]:
    tests = index(rows)
    for platform in {key[0] for key in tests}:
        missing = (NATIVE | PYTHON) - {
            suite for host, suite, _ in tests if host == platform
        }
        if missing:
            raise ValueError(f"{platform} missing suites {sorted(missing)}")
    return tests


def compare(rows: list[Row], candidate: list[Row]) -> dict[str, list[Key]]:
    before, after = freeze(rows), index(candidate)
    result: dict[str, list[Key]] = {
        k: []
        for k in (
            "passed",
            "retired",
            "replaced",
            "skipped",
            "failed",
            "missing",
            "extra",
        )
    }
    for key, old in before.items():
        _, suite, node = key
        name = node.split("::")[-1]
        if suite == "test_linear_solvers":
            name = name.partition("[")[0]
        new = after.pop(key, None)
        if name in RETIRED.get(suite, set()):
            result["retired"].append(key)
            if new:
                result["extra"].append(key)
            continue
        if name.partition("[")[0] in REPLACED.get(suite, set()):
            result["replaced"].append(key)
        if new is None:
            result["missing"].append(key)
        elif new["status"] == "skip":
            result["skipped"].append(key)
            if not old.get("reason") or old != new:
                result["failed"].append(key)
        elif (
            new["status"] not in ("pass", "refusal")
            or old != new
            or (new["status"] == "refusal" and not new.get("cause"))
        ):
            result["failed"].append(key)
        else:
            result["passed"].append(key)
    result["extra"] = result["extra"] + sorted(after)
    for platform in {k[0] for k in before}:
        for suite in (NATIVE | PYTHON) - {
            s for p, s, _ in result["passed"] if p == platform
        }:
            result["failed"].append((platform, suite, "no applicable passes"))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("incumbent", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--freeze", type=Path)
    mode.add_argument("--candidate", type=Path)
    args = parser.parse_args()
    rows = json.loads(args.incumbent.read_bytes())
    if args.freeze:
        freeze(rows)
        with args.freeze.open("x") as output:
            json.dump(rows, output, sort_keys=True)
    else:
        report = compare(rows, json.loads(args.candidate.read_bytes()))
        print(json.dumps(report))
        raise SystemExit(int(any(report[k] for k in ("failed", "missing", "extra"))))
