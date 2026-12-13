"""Check one build's ethane measurements against its own fixed-operand oracle."""

import csv
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60
out = Path(sys.argv[1])
quantities = ("C", "CT", "p0", "p1")
inputs = ("T0", "T1", "V0", "V1", "m", "sigma", "epsilon", "mass", "insertion", "sign")


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def operands(row):
    values = {name: float.fromhex(row[name]) for name in inputs}
    if not all(math.isfinite(x) for x in values.values()):
        raise ValueError(f"nonfinite operands {values}")
    return values


def number(row, field):
    # The timing driver prints round-trippable binary64 columns.
    value = float(row[field])
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {field}")
    return Decimal.from_float(value)


def compare(row, reference):
    dt = number(row, "temperature_coefficient")
    sign = Decimal.from_float(path["sign"])
    values = (
        sign * number(row, "value"),
        sign * number(row, "coefficient") / dt,
        number(row, "pressure0"),
        number(row, "pressure1"),
    )
    radii = (
        number(row, "fixed0"),
        number(row, "error") / abs(dt),
        number(row, "pressure_floor0"),
        number(row, "pressure_floor1"),
    )
    for quantity, value, radius in zip(quantities, values, radii, strict=True):
        discrepancy = abs(value - reference[quantity])
        yield {
            "case": row["case"],
            "repetition": row["repetition"],
            "quantity": quantity,
            "value": str(value),
            "reference": str(reference[quantity]),
            "radius": str(radius),
            "discrepancy": str(discrepancy),
            "enclosed": discrepancy < radius,
        }


(oracle,) = rows(out / "source-same-operands.csv")
path = operands(oracle)
expected = {
    "T0": 280,
    "T1": 280,
    "m": 1.6069,
    "sigma": 3.5206,
    "epsilon": 191.42,
    "mass": 0.03007,
    "insertion": 1,
    "sign": -1,
}
if (
    int(oracle["precision_bits"]) != 113
    or path["V0"] <= 0
    or path["V1"] <= 0
    or any(path[key] != value for key, value in expected.items())
):
    raise ValueError(f"wrong binary128 source case {oracle}")
reference = {key: Decimal(oracle[key]) for key in quantities}
legacy = {
    row["quantity"]: Decimal(row["reference"])
    for row in rows(Path(__file__).with_name("source-binary128.csv"))
    if row["mask"] == "0" and row["sign"] == "-1"
}

results, historical, failures = [], [], []
pairs = {}
for row in rows(out / "timing-pure-reference.log"):
    if not row["case"].startswith("ethane-source_") or not row["region"].startswith(
        "reference_"
    ):
        continue
    case, repetition, arm = row["case"], int(row["repetition"]), row["region"]
    pair = pairs.setdefault((case, repetition), {})
    if arm in pair or operands(row) != path:
        failures.append(f"duplicate or mismatched operands {case} {repetition} {arm}")
        continue
    pair[arm] = row
    if arm == "reference_error":
        if number(row, "temperature_coefficient") != path["T1"]:
            failures.append(f"wrong thermal direction {case} {repetition}")
            continue
        results.extend(compare(row, reference))
        historical.extend(compare(row, legacy))

repetitions = {rep for _, rep in pairs} | {0}
if set(pairs) != {
    (f"ethane-source_{side}", rep) for side in "AB" for rep in repetitions
}:
    failures.append("missing ethane A/B measurements")
for key, pair in pairs.items():
    if set(pair) != {"reference_control", "reference_error"}:
        failures.append(f"missing control or capture {key}")
    elif any(
        number(pair["reference_control"], field)
        != number(pair["reference_error"], field)
        for field in ("value", "coefficient")
    ):
        failures.append(f"capture changed ethane contraction {key}")

sites = rows(out / "methanol-site.csv")
paired = (
    "C",
    "CT",
    "V0",
    "V1",
    "site_factorizations",
    "site_solves",
    "pressure_factorizations",
    "pressure_solves",
)
if [row["index"] for row in sites] != list("0123") or any(
    row["identical"] != "1"
    or row["match"] != "1"
    or any(
        number(row, f"control_{key}") != number(row, f"capture_{key}") for key in paired
    )
    or number(row, "increment") <= 0
    or number(row, "reported") <= number(row, "arithmetic")
    for row in sites
):
    failures.append(
        "methanol work, coefficients or independently propagated site floors differ"
    )

# The historical CSV lacks its operands. Retain those differences separately from the gate.
(out / "source-reference-historical.json").write_text(
    json.dumps(
        {
            "legacy_csv_unknown_operands": historical,
            "original_same_operand_misses": {
                "source": "https://github.com/tannerpolley/epcsaft/issues/554#issuecomment-7672633941",
                "V0": "0x1.47d8ce367e93p-14",
                "V1": "0x1.9d24d2f474fbap-13",
                "CT": {"discrepancy": 1.338e-16, "radius": 6.904e-18},
                "p0": {"discrepancy": 7.407e-8, "radius": 7.279e-9},
                "p1": {"discrepancy": 9.995e-7, "radius": 6.613e-9},
            },
        },
        indent=2,
    )
)
(out / "source-reference-comparison.json").write_text(json.dumps(results, indent=2))
for result in results:
    if result["repetition"] == "0" or not result["enclosed"]:
        print(result)
if not results or not all(row["enclosed"] for row in results):
    failures.append("binary128 discrepancies outside reported radii or missing results")
if failures:
    raise ValueError(f"source reference qualification failed {failures}")
