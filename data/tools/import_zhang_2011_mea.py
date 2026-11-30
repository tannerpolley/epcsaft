#!/usr/bin/env python3
"""Transcribe Zhang, Que and Chen (2011) Table 3 and centre its MEA cubic."""

import argparse
import json
from decimal import Decimal
from math import comb
from pathlib import Path


def write_record(path: Path) -> None:
    # Table 3 gives J/(kmol K) with successive powers of T in kelvin.
    printed = ["1.3207E+04", "2.8158E+02", "-1.5130E-01", "3.1287E-05"]
    molar = [Decimal(value) / 1000 for value in printed]
    centre = Decimal("298.15")
    centred = [
        sum(molar[j] * comb(j, k) * centre ** (j - k) for j in range(k, len(molar)))
        for k in range(len(molar))
    ]
    document = {
        "schema": "ideal-gas-cp-polynomial-records",
        "schema_version": 1,
        "source_id": "zhang-que-chen-2011",
        "standard_pressure_Pa": 100000.0,
        "coefficient_order": "ascending-centred-powers",
        "species": [{
            "species_id": "monoethanolamine",
            "phase": "gas",
            "locator": "Zhang, Que and Chen (2011), Table 3 (Aspen Databank)",
            "source_coefficients": printed,
            "source_coefficient_basis": "J/(kmol K), ascending powers of T in K",
            "coefficients": [float(value) for value in centred],
            "lower_K": 283.0,
            "upper_K": 1000.0,
            "endpoint_inclusion": "open",
            "reference_temperature_K": float(centre),
            "reference_enthalpy_J_per_mol": 0.0,
            "reference_entropy_J_per_mol_K": 0.0,
            "reference_basis": "Declared sensible enthalpy and entropy zero at 298.15 K and 1 bar",
        }],
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    write_record(parser.parse_args().output)
