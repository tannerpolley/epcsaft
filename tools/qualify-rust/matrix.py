"""Emit the native Actions matrix or check a directory of per-job result.json files."""

import argparse
import hashlib
import json
import re
from pathlib import Path

TARGETS = {
    "wheel": {
        "manylinux_2_28_x86_64": "ubuntu-24.04",
        "manylinux_2_28_aarch64": "ubuntu-24.04-arm",
        "macosx_arm64": "macos-15",
        "macosx_x86_64": "macos-15-intel",
        "win_amd64": "windows-2022",
    },
    "conda": {
        "linux-64": "ubuntu-24.04",
        "osx-arm64": "macos-15",
        "osx-64": "macos-15-intel",
        "win-64": "windows-2022",
    },
}
MATRIX = [
    {
        "channel": channel,
        "platform": platform,
        "host": host,
        "python": python,
        "abi": "cp" + python.replace(".", ""),
        "artifact": f"{channel}-{platform}-{python}",
    }
    for channel, platforms in TARGETS.items()
    for platform, host in platforms.items()
    for python in ("3.12", "3.13", "3.14")
]


def valid_tag(platform: str, tag: str) -> bool:
    if platform.startswith("macosx_"):
        return bool(
            re.fullmatch(r"macosx_\d+_\d+_" + platform.removeprefix("macosx_"), tag)
        )
    return tag == platform


def validate(rows: list[dict[str, str]]) -> dict[str, list[str]]:
    expected = {row["artifact"]: row for row in MATRIX}
    report: dict[str, list[str]] = {
        key: [] for key in ("missing", "failed", "unverified", "invalid")
    }
    seen = set()
    pins = set()
    for row in rows:
        name = row.get("artifact", "")
        if (
            name not in expected
            or name in seen
            or any(row.get(k) != v for k, v in expected[name].items())
        ):
            report["invalid"].append(name)
            continue
        seen.add(name)
        status = row.get("status")
        if status in ("failed", "unverified"):
            report[status].append(name)
        elif (
            status != "pass"
            or not valid_tag(row["platform"], row.get("tag", ""))
            or not all(
                re.fullmatch("[a-f0-9]{64}", row.get(k, ""))
                for k in ("sha256", "manifest_sha256", "lock_sha256")
            )
            or not re.fullmatch("[a-f0-9]{40}", row.get("revision", ""))
        ):
            report["invalid"].append(name)
        else:
            pins.add((row["revision"], row["lock_sha256"]))
    if len(pins) > 1:
        report["invalid"].append("mixed revision or Cargo.lock")
    report["missing"] = sorted(set(expected) - seen)
    return report


def verify(stage: Path, evidence: Path) -> None:
    """Promote only the exact build for which both preceding gates supplied evidence."""
    path = stage / "result.json"
    job = json.loads(path.read_bytes())
    extension = "*.whl" if job["channel"] == "wheel" else "*.conda"
    folder = (
        stage / "dist" if job["channel"] == "wheel" else stage / "out" / job["platform"]
    )
    (artifact,) = folder.glob(extension)
    if (
        hashlib.sha256(artifact.read_bytes()).hexdigest() != job["sha256"]
        or hashlib.sha256((stage / "manifest.json").read_bytes()).hexdigest()
        != job["manifest_sha256"]
    ):
        raise ValueError("staged candidate or manifest changed")
    pins = json.loads((evidence / "identity.json").read_bytes())
    for field in ("artifact", "host", "sha256", "revision", "lock_sha256"):
        if pins[field] != job[field]:
            raise ValueError(f"wrong evidence {field}")
    for name in ("incumbent", "candidate", "cpp", "rust"):
        raw = (evidence / f"{name}.json").read_bytes()
        if hashlib.sha256(raw).hexdigest() != pins[name]:
            raise ValueError(f"wrong {name} digest")
        if name in ("incumbent", "candidate"):
            if {row["platform"] for row in json.loads(raw)} != {job["platform"]}:
                raise ValueError("wrong inventory platform")
        elif raw != (stage / f"replay/{name}.json").read_bytes():
            raise ValueError("replay inputs changed")
    coverage = json.loads((stage / "coverage.json").read_bytes())
    totals = json.loads((stage / "replay/summary.json").read_bytes())["totals"]
    if not coverage["passed"] or any(
        coverage[k] for k in ("failed", "missing", "extra")
    ):
        raise ValueError("incomplete coverage")
    if not totals or any(
        t["host"] != job["host"]
        or t["artifact"] != job["artifact"]
        or t["fail"]
        or t["undecided"]
        or not (t["pass"] or t["bounded"])
        for t in totals
    ):
        raise ValueError("incomplete replay")
    job["status"] = "pass"
    path.write_text(json.dumps(job))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--evidence", type=Path)
    args = parser.parse_args()
    if args.verify:
        if not args.evidence:
            parser.error("--verify requires --evidence")
        verify(args.verify, args.evidence)
        raise SystemExit(0)
    if args.results:
        report = validate(
            [json.loads(p.read_bytes()) for p in args.results.rglob("result.json")]
        )
        print(json.dumps(report))
        raise SystemExit(int(any(report.values())))
    print(json.dumps({"include": MATRIX}, separators=(",", ":")))
