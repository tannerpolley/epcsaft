#!/usr/bin/env python3
"""Transcribe the pinned CEA thermo.inp gas records into the NASA Glenn packet."""

import argparse
import hashlib
import json
from pathlib import Path


def import_records(source: Path, packet: Path) -> None:
    selection = json.loads(Path(__file__).with_suffix(".json").read_text())
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != selection["source_sha256"]:
        raise ValueError("thermo.inp SHA-256 differs from the pinned NASA CEA file")
    lines = raw.splitlines(keepends=True)
    species, excerpts = [], []
    for species_id, selected in selection["species"].items():
        name = selected["name"]
        [start] = [i for i, line in enumerate(lines) if line[:18].strip() == name.encode()]
        header = lines[start + 1]
        count = int(header[:2])
        if header[51:52] != b"0" or count < 1:
            raise ValueError(f"{name}: expected an interval record for a gas")
        excerpts.extend(lines[start:start + 2 + 3 * count])
        intervals = []
        h298_minus_h0 = float(lines[start + 2][65:80])
        for i in range(start + 2, start + 2 + 3 * count, 3):
            bounds, a, b = lines[i:i + 3]
            if bounds[22:23] != b"7" or float(bounds[65:80]) != h298_minus_h0:
                raise ValueError(f"{name}: unexpected NASA9 interval header")
            fields = [a[k:k + 16] for k in range(0, 80, 16)] + [b[k:k + 16] for k in (0, 16, 48, 64)]
            intervals.append({
                "lower_K": float(bounds[:11]), "upper_K": float(bounds[11:22]),
                "coefficients": [float(field.replace(b"D", b"E")) for field in fields],
            })
        low = intervals[0]
        if "appendix_lower_K" in selected:
            low["cea_2021_distribution_lower_K"] = low["lower_K"]
            low["lower_K"] = float(selected["appendix_lower_K"])
        page = selected.get("appendix_page")
        locator = "NASA/TP-2002-211556 Appendix D"
        if page:
            locator += f", printed p. {page} (PDF p. {page + 8})"
        species.append({
            "species_id": species_id, "nasa_name": name, "phase": "gas",
            "reference_date_code": header[3:9].decode().strip(),
            "source_comment": lines[start][18:].decode().strip(),
            "locator": f"{locator}, {name} gas record",
            "molar_mass_g_per_mol": float(header[52:65]),
            "formation_enthalpy_298_15_J_per_mol": float(header[65:80]),
            "h298_15_minus_h0_J_per_mol": h298_minus_h0,
            "intervals": intervals,
        })

    document = {
        "schema": "nasa-glenn-nasa9-records",
        "schema_version": 1,
        "source_id": "mcbride-zehe-gordon-2002",
        "gas_constant_J_per_mol_K": 8.314510,
        "standard_pressure_Pa": 100000.0,
        "coefficient_order": ["a1", "a2", "a3", "a4", "a5", "a6", "a7", "b1", "b2"],
        "interval_note": (
            "Bounds follow NASA/TP-2002-211556 Appendix D. The higher first-interval lower bound in CEA 2021 "
            "is retained as cea_2021_distribution_lower_K where it differs."
        ),
        "species": species,
    }
    (packet / "parameters").mkdir(parents=True, exist_ok=True)
    (packet / "sources").mkdir(parents=True, exist_ok=True)
    (packet / "parameters/nasa9-records.json").write_text(json.dumps(document, indent=1) + "\n")
    (packet / "sources/cea-thermo-inp-excerpt.txt").write_bytes(b"".join(excerpts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("thermo_inp", type=Path)
    parser.add_argument("packet", type=Path)
    args = parser.parse_args()
    import_records(args.thermo_inp, args.packet)
