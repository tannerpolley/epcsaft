"""Reduce native verification and instruction records for #360 B."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path

ARMS = ("incumbent", "euler", "forward", "wide", "jet-fixed", "jet-dynamic")
KEYS = ("ionic", "mea")
CONTROLS = ("C4-lle", "C2-bubble", "C1-fixed")
WIDTHS = {"ionic": (6,), "mea": (4, 10)}
COLUMNS = (
    "order",
    "kind",
    "declared",
    "width",
    "sites",
    "path",
    "zero",
    "traced",
    "recording",
)
ORDERS = (
    "Value",
    "Gradient",
    "PressureSlope",
    "Hessian",
    "PhaseHessian",
    "IsothermalPhaseHessian",
    "StateHessian",
    "FixedParameterHessian",
    "FixedParameterGradient",
    "FixedParameterStateHessian",
    "PhaseGradient",
    "IsothermalPhaseGradient",
)


def load(directory, label, case, mode):
    return json.loads((directory / f"{label}-{case}.{mode}.json").read_text())


def counts(directory, case, mode):
    contents = (
        (directory / f"base-{case}.{mode}.tsv").read_text().rsplit("BEGIN\n", 1)[1]
    )
    for line in contents.splitlines():
        row = line.split("\t")
        yield (
            dict(zip(COLUMNS, row)),
            [float.fromhex(x) for x in row[len(COLUMNS) + 2 :]],
        )


def instructions(directory, label, case):
    stats = directory / f"{label}-{case}.stat.csv"
    with stats.open() as file:
        row = next(
            line
            for line in csv.reader(file)
            if len(line) >= 3 and line[2] == "instructions:u"
        )
    return int(row[0]) / load(directory, label, case, "stat")["calls"]


def verification(row, arm):
    if "error" in row:
        return None
    suffix = (
        "value",
        "gradient",
        "direct_gradient",
        "rank_gradient",
        "completion",
        "direct",
        "rank",
    )
    hessian_checks = ("completion", "direct", "rank")
    euler_checks = ("incumbent", "completion", "direct", "rank")
    return {
        "hessian": max(
            row[f"{key}_check"]["peak_allowance_fraction"] for key in hessian_checks
        ),
        "agreement": max(
            row[f"{key}_check"]["peak_allowance_fraction"] for key in suffix
        ),
        "misses": sum(len(row[f"{key}_check"]["misses"]) for key in suffix),
        "euler": max(
            row[f"euler_{key}"]["peak_allowance_fraction"] for key in euler_checks
        ),
        "unchanged": row["completion_preserves_bits"],
        "direct_bits": all(
            row[f"direct_{key}_bits"] for key in ("value", "gradient", "hessian")
        ),
        "bits_required": arm.startswith("jet") or arm == "wide",
    }


def admitted(check):
    return check and (
        not check["misses"]
        and check["euler"] <= 1
        and check["unchanged"]
        and (check["direct_bits"] or not check["bits_required"])
    )


def price(row):
    return (row["raw_instructions"] - row["overhead_instructions"]) / row["calls"]


def check_groups(directory):
    data = {}
    for arm in ARMS:
        data[arm] = {}
        for case in KEYS + CONTROLS:
            record = load(directory, arm, case, "verify")
            data[arm][case] = [
                verification(phase["probe"], arm) for phase in record["phases"]
            ]
    return data


def projection(directory, arm, case, checks):
    baseline = load(directory, "incumbent", case, "price")["phases"]
    trial = load(directory, arm, case, "price")["phases"]
    buckets = {}
    for row, amounts in counts(directory, case, "counts"):
        if row["declared"] != "1" or row["order"] not in {"5", "11"}:
            continue
        width = int(row["width"])
        assert row["zero"] in {"hit", "miss"} and row["recording"] == "0"
        hit = row["zero"] == "hit"
        # Associate requests with a solved phase using the closest normalized amounts.
        total = sum(amounts)
        phase = min(
            (
                i
                for i, point in enumerate(baseline)
                if sum(x > 0 for x in point["x"]) + 1 == width
            ),
            key=lambda i: sum(
                abs(x - n / total) for x, n in zip(baseline[i]["x"], amounts)
            ),
        )
        key = (phase, width, row["kind"], int(row["sites"]), row["path"], hit)
        if key not in buckets:

            def lookup(prices, phase=phase, row=row, hit=hit):
                return next(
                    p
                    for p in prices[phase]["probe"]
                    if p["declared"] and p["kind"] == row["kind"] and p["hit"] == hit
                )

            ref = lookup(baseline)
            record = {
                "phase": phase,
                "width": width,
                "kind": row["kind"],
                "sites": int(row["sites"]),
                "path": row["path"],
                "hit": hit,
                "count": 0,
                "reference": price(ref),
            }
            if admitted(checks[phase]):
                data = lookup(trial)
                # Every priced call is on a previously recorded tape (or the jet).
                assert data["recordings"] == 0
                record["candidate"] = price(data)
            buckets[key] = record
        buckets[key]["count"] += 1
    return list(buckets.values())


def options(results, arm):
    per_case = results[arm]["by_width"]
    for widths in ((4,), (6,), (10,), (4, 6), (4, 10), (6, 10), (4, 6, 10)):
        if any(
            per_case[case][str(width)] is None
            for case in KEYS
            for width in WIDTHS[case]
            if width in widths
        ):
            continue
        saves = {
            case: sum(per_case[case][str(w)] for w in WIDTHS[case] if w in widths)
            for case in KEYS
        }
        if min(saves.values()) >= 0 and max(saves.values()) >= 0.01:
            yield (sum(saves.values()), widths, saves)


def main():
    directory = Path(sys.argv[1])
    check_data = check_groups(directory)
    out = {}
    for arm in ARMS:
        out[arm] = {
            "check": check_data[arm],
            "cells": {},
            "by_width": {},
            "projected_instructions": {},
        }
        for case in KEYS:
            entry = out[arm]
            cells = projection(directory, arm, case, check_data[arm][case])
            whole = instructions(directory, "base", case)
            entry["cells"][case] = cells
            by_width = {}
            for width in WIDTHS[case]:
                rows = [r for r in cells if r["width"] == width]
                by_width[str(width)] = (
                    sum(r["count"] * (r["reference"] - r["candidate"]) for r in rows)
                    / whole
                    if all("candidate" in r for r in rows)
                    else None
                )
            entry["by_width"][case] = by_width
            change = sum(by_width.values()) if None not in by_width.values() else None
            entry["projected_instructions"][case] = (
                None if change is None else whole * (1 - change)
            )
    ranking = [
        (arm, *max(choices)) for arm in ARMS[1:] if (choices := list(options(out, arm)))
    ]
    ranking.sort(key=lambda row: (row[0].startswith("jet"), -row[1]))
    result = {
        "baseline_instructions": {
            case: instructions(directory, "base", case) for case in KEYS
        },
        "ranked_dispatches": [
            {"arm": a, "widths": w, "savings": s} for a, _, w, s in ranking
        ],
        "arms": out,
    }
    with (directory / "counts.csv").open("w") as file:
        writer = csv.writer(file)
        writer.writerow(("case", "mode", *COLUMNS, "count"))
        for case in KEYS + CONTROLS:
            for mode in ("counts", "trace"):
                summary = Counter(
                    tuple(r[k] for k in COLUMNS)
                    for r, _ in counts(directory, case, mode)
                )
                writer.writerows(
                    (case, mode, ORDERS[int(key[0])], *key[1:], value)
                    for key, value in sorted(summary.items())
                )
    (directory / "projection.json").write_text(json.dumps(result, indent=2) + "\n")
    for arm in ARMS:
        print(
            arm,
            result["arms"][arm]["projected_instructions"],
            result["arms"][arm]["by_width"],
        )
    print("Screened dispatches:", result["ranked_dispatches"])


if __name__ == "__main__":
    main()
