"""Keep Held 2014 parameter inputs out of public archives and supply them to tests only."""
import argparse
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
PRIVATE_INPUTS = (
    *(f"data/packets/{packet}" for packet in PRIVATE_PACKETS),
    "engine/tests/cases/sodium-acetate-butanol-reacting-lle/inputs/parameters-hmf.json",
    "engine/tests/cases/competitor-cross-check/inputs/cases.json",
    "engine/tests/cases/competitor-cross-check/results/clapeyron-nacl-activity-rows.csv",
    "engine/tests/cases/competitor-cross-check/results/feos-nacl-activity-rows.csv",
)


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
    if args.mode == "restore":
        for name, payload in contents.items():
            target = args.root / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(payload)
    else:
        # Catch unchanged copies under a different name, too.
        originals = set(contents.values())
        sizes = {len(payload) for payload in originals}
        for path in args.root.rglob("*"):
            if path.is_file() and path.stat().st_size in sizes and path.read_bytes() in originals:
                raise SystemExit(f"Private qualification input copied to {path}")


if __name__ == "__main__":
    main()
