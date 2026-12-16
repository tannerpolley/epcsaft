"""Compare retained JSON arrays of scalar A/B observations. Output must be a fresh directory."""

import argparse
import json
import math
import shutil
import struct
from pathlib import Path
from typing import Any, TypeGuard

Row = dict[str, Any]
Key = tuple[str, str, str, str]
RTOL = 1e-12


def finite(x: Any) -> TypeGuard[float]:
    return type(x) in (int, float) and math.isfinite(x)


def disposition(a: Row, b: Row) -> str:
    varying = {"value", "estimate", "evidence"}
    if not {"unit", "status", "cause", "order"} <= a.keys() or any(
        a.get(k) != b.get(k) or k not in a or k not in b
        for k in (a.keys() | b.keys()) - varying
    ):
        return "fail"
    if a["status"] in ("missing", "undecided"):
        return "undecided"
    if a["status"] == "refusal":
        return (
            "pass" if a["cause"] and "value" not in a and "value" not in b else "fail"
        )
    if a["status"] != "pass":
        return "fail"
    x, y = a.get("value"), b.get("value")
    if not finite(x) or not finite(y):
        return "fail"
    if a.get("exact"):
        return "pass" if struct.pack("!d", x) == struct.pack("!d", y) else "fail"
    scale = a.get("scale", max(abs(x), abs(y)))
    if (
        not finite(scale)
        or scale < 0
        or ("scale" in a and (not scale or not a.get("expected_zero")))
    ):
        return "fail"
    delta = abs(x - y)
    if delta <= max(1e-12 * scale, RTOL * scale):
        return "pass"
    if (
        a["order"] not in ("E4", "E5")
        or a.get("kind") != "derivative"
        or a.get("procedure") not in ("relabel", "wider")
    ):
        return "fail"
    for row in (a, b):
        if (
            not finite(row.get("estimate"))
            or row["estimate"] < 0
            or not row.get("evidence")
        ):
            return "fail"
    bound = a["estimate"] + b["estimate"]
    return "bounded" if finite(bound) and delta <= bound else "fail"


def index(path: Path) -> dict[Key, Row]:
    result = {}
    for row in json.loads(path.read_bytes()):
        key = (row["host"], row["suite"], row["artifact"], row["key"])
        if key in result or not all(key):
            raise ValueError(f"duplicate or empty replay key {key}")
        result[key] = row
    if not result:
        raise ValueError("empty replay")
    return result


def replay(cpp: Path, rust: Path, out: Path) -> bool:
    out.mkdir(parents=True, exist_ok=False)
    for source, name in ((cpp, "cpp.json"), (rust, "rust.json")):
        shutil.copyfile(source, out / name)
    a, b = index(out / "cpp.json"), index(out / "rust.json")
    totals: dict[tuple[str, str, str], dict[str, int]] = {}
    comparisons = []
    for key in sorted(a.keys() | b.keys()):
        status = disposition(a[key], b[key]) if key in a and key in b else "undecided"
        counts = totals.setdefault(
            key[:3], dict.fromkeys(("pass", "bounded", "fail", "undecided"), 0)
        )
        counts[status] += 1
        comparisons.append({"identity": key, "disposition": status})
    summary = []
    for (host, suite, artifact), counts in totals.items():
        summary.append(dict(host=host, suite=suite, artifact=artifact, **counts))
    (out / "summary.json").write_text(
        json.dumps({"totals": summary, "rows": comparisons}, indent=2)
    )
    return all(not (c["fail"] or c["undecided"]) for c in totals.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cpp", type=Path)
    parser.add_argument("rust", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    raise SystemExit(int(not replay(args.cpp, args.rust, args.out)))
