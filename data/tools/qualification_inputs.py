"""Keep Held 2014 parameter inputs out of public archives and supply them to tests only."""
import argparse
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Independent of export-ignore so a missing attribute fails release qualification.
PRIVATE_PACKETS = (
    "held-2014-strategy2",
    "held-2014-nacl-temperature-refit",
    "held-2014-chloride-activity-refit",
    "held-2014-chloride-mixture-refit",
    # The following refits retain the Table 2 Mg and Ca energies. Activity /1 does not.
    "figiel-2025-chloride-activity-refit/2",
    "figiel-2025-chloride-mixture-refit",
    "iron-iii-chloride-fixed-geometry",
    "sodium-acetate-butanol-reacting-lle",
)
LAWS = "engine/tests/native/fixtures/held-2014.inc"
CROSS = "engine/tests/cases/competitor-cross-check"
PRIVATE_INPUTS = (
    *(f"data/packets/{packet}" for packet in PRIVATE_PACKETS),
    "engine/tests/cases/sodium-acetate-butanol-reacting-lle/inputs/parameters-hmf.json",
    LAWS,
    f"{CROSS}/inputs/held-2014.json",
    f"{CROSS}/results/clapeyron-nacl-activity-rows.csv",
    f"{CROSS}/results/feos-nacl-activity-rows.csv",
)

# Git substitutes the revision only on export. Even a partial restore requires full qualification.
PUBLIC_ARCHIVE = not "$Format:%H$".startswith("$") and not any((ROOT / p).exists() for p in PRIVATE_INPUTS)


def private_packet(ref: str) -> bool:
    return ref in PRIVATE_PACKETS or ref.partition("/")[0] in PRIVATE_PACKETS


def check_transcriptions(root: Path, contents: dict[str, bytes]) -> None:
    # Compare with committed private sources so the guard itself never publishes the values.
    model = json.loads(contents[f"{CROSS}/inputs/held-2014.json"])
    cases = json.loads((root / CROSS / "inputs/cases.json").read_bytes())
    if "C3" in cases["models"] or any(q.get("kcl") == model["pairs"][1][2] for q in cases["requests"]):
        raise SystemExit("Private Held coefficients in cases.json")
    values = (model["components"][1]["epsilon"], model["components"][2]["sigma"], model["pairs"][1][2])
    triplet = rb"\s*,\s*".join(re.escape(str(v).encode()) + rb"(?:\.0)?" for v in values)
    laws = set(re.findall(rb"\b\d+\.\d{5,}\b", contents[LAWS]))
    for path in (root / "engine/tests").rglob("*"):
        if path.suffix not in {".py", ".cpp", ".hpp", ".inc"}:
            continue
        source = path.read_bytes()
        if (any(value in source for value in laws) or re.search(triplet, source)
                or (b"chloride-anion" in source and b"segment_diameter" in source
                    and re.search(rb"chloride-anion[^\n]*\b" + re.escape(str(values[1]).encode()) + rb"\b", source))):
            raise SystemExit(f"Private Held transcription in {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("check", "restore"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    if leaked := [p for p in PRIVATE_INPUTS if (args.root / p).exists()]:
        raise SystemExit(f"Private qualification inputs in source archive: {leaked}")
    # Read committed bytes only, including when the local checkout has pending edits.
    files = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", "HEAD", "--", *PRIVATE_INPUTS], cwd=ROOT, text=True
    ).splitlines()
    contents = {p: subprocess.check_output(["git", "show", f"HEAD:{p}"], cwd=ROOT) for p in files}
    if missing := [p for p in PRIVATE_INPUTS if not any(f == p or f.startswith(p + "/") for f in files)]:
        raise SystemExit(f"Missing private qualification inputs: {missing}")
    if args.mode == "restore":
        for name, payload in contents.items():
            target = args.root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(payload)
        # A public native build has no dependency on the previously absent include.
        source = args.root / "engine/tests/native/properties_temperature_law_checks.cpp"
        if source.is_file():
            source.touch()
    else:
        check_transcriptions(args.root, contents)
        # Catch unchanged copies under a different name, too.
        originals = set(contents.values())
        sizes = {len(payload) for payload in originals}
        for path in args.root.rglob("*"):
            if path.is_file() and path.stat().st_size in sizes and path.read_bytes() in originals:
                raise SystemExit(f"Private qualification input copied to {path}")


if __name__ == "__main__":
    main()
