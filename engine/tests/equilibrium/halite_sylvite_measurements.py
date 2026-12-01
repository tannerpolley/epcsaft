"""Release report for the 298.15 K invariant.

From engine/: ../.venv/bin/python -m pytest -q tests/equilibrium/halite_sylvite_measurements.py
Use --junitxml to retain comparisons.
"""

import csv
from pathlib import Path
from typing import Any

from tests.equilibrium.test_halite_sylvite import INVARIANT_FEED, TERNARY, liquid_molalities, mixture, problem, solve
from tests.native_inputs import HALITE_T


def test_halite_sylvite_invariant_measurements(evidence: Any) -> None:
    result = solve(mixture(TERNARY), problem(HALITE_T, *INVARIANT_FEED), evidence, "halite-sylvite/release")
    _, nacl, kcl, _ = liquid_molalities(result)
    with Path(__file__).with_name("halite_sylvite_invariant.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            screen = float(row["screen_rtol"]) if row["screen_rtol"] else None
            for salt, actual in (("nacl", nacl), ("kcl", kcl)):
                reference = float(row[f"{salt}_mol_per_kg"])
                relative_difference = (actual - reference) / reference
                evidence.compare(
                    f"halite-sylvite/release/{salt}", actual, reference, source=row["source"],
                    locator=row["locator"], relative_difference=relative_difference, screen=screen,
                    within_screen=None if screen is None else abs(relative_difference) <= screen,
                )
