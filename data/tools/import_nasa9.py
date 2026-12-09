#!/usr/bin/env python3
"""Transcribe the pinned CEA thermo.inp.

Use --catalog with a packet root to generate both catalog versions. Put the
pinned LICENSE.txt and NOTICE.txt beside thermo.inp. Without --catalog, supply
the version 1 packet directory to reproduce the historical JSON and excerpt.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import re
import tomllib
from collections import Counter
from itertools import pairwise
from pathlib import Path

GAS_PACKET = "nasa-glenn-2002-ideal-gas"
CONDENSED_PACKET = "nasa-cea-condensed-thermochemistry"
HISTORICAL_PACKET = Path(__file__).resolve().parents[1] / "packets" / GAS_PACKET / "1"
SOURCE_ID = "nasa-cea-thermo-inp"
METHOD_ID = "mcbride-zehe-gordon-2002"
COEFFICIENT_ORDER = ["a1", "a2", "a3", "a4", "a5", "a6", "a7", "b1", "b2"]
EXPONENTS = (-2, -1, 0, 1, 2, 3, 4, 0)  # Seven terms and the unused eighth column.


def checked_bytes(path: Path, sha256: str) -> bytes:
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != sha256:
        raise ValueError(f"{path.name} SHA-256 differs from the pinned NASA CEA file")
    return raw


def nasa9_intervals(lines: list[str], locator: str) -> tuple[list[dict], float]:
    intervals: list[dict] = []
    increments = set()
    for i in range(0, len(lines), 3):
        bounds, a, b = lines[i:i + 3]
        exponents = tuple(float(bounds[k:k + 5]) for k in range(23, 63, 5))
        if bounds[22] != "7" or exponents != EXPONENTS or b[32:48].strip() not in {"", "0.000000000D+00"}:
            raise ValueError(f"{locator}: unsupported NASA9 coefficient layout")
        fields = [a[k:k + 16] for k in range(0, 80, 16)] + [b[k:k + 16] for k in (0, 16, 48, 64)]
        if any(not re.fullmatch(r"[+-]?\d\.\d{9}D[+-]\d{2}", field.strip()) for field in fields):
            raise ValueError(f"{locator}: unexpected NASA9 Fortran D field")
        intervals.append({
            "lower_K": float(bounds[:11]), "upper_K": float(bounds[11:22]),
            "coefficients": [float(field.replace("D", "E")) for field in fields],
        })
        increments.add(float(bounds[65:80]))
    if len(increments) != 1:
        raise ValueError(f"{locator}: inconsistent H(298.15 K) - H(0) metadata")
    return intervals, increments.pop()


def gas_document(species: list[dict], source_id: str, interval_note: str) -> dict:
    return {
        "schema": "nasa-glenn-nasa9-records",
        "schema_version": 1,
        "source_id": source_id,
        "gas_constant_J_per_mol_K": 8.314510,
        "standard_pressure_Pa": 100000.0,
        "coefficient_order": COEFFICIENT_ORDER,
        "interval_note": interval_note,
        "species": species,
    }


def import_records(source: Path, packet: Path) -> None:
    selection = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    lines = checked_bytes(source, selection["source_sha256"]).splitlines(keepends=True)
    species, excerpts = [], []
    for species_id, selected in selection["species"].items():
        name = selected["name"]
        [start] = [i for i, line in enumerate(lines) if line[:18].strip() == name.encode()]
        header = lines[start + 1]
        count = int(header[:2])
        if int(header[50:52]) != 0 or count < 1:
            raise ValueError(f"{name}: expected an interval record for a gas")
        excerpt = lines[start:start + 2 + 3 * count]
        excerpts.extend(excerpt)
        intervals, h298_minus_h0 = nasa9_intervals([line.decode("ascii") for line in excerpt[2:]], name)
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

    document = gas_document(
        species, METHOD_ID,
        "Bounds follow NASA/TP-2002-211556 Appendix D. The higher first-interval lower bound in CEA 2021 "
        "is retained as cea_2021_distribution_lower_K where it differs.",
    )
    write_files(packet, {
        "parameters/nasa9-records.json": json_bytes(document),
        "sources/cea-thermo-inp-excerpt.txt": b"".join(excerpts),
    })


def source_rows(raw: bytes) -> list[dict]:
    """Walk both CEA sections using the record lengths and explicit end markers."""
    lines = raw.decode("ascii").splitlines()
    index = lines.index("thermo") + 2
    records = []
    for section in ("products", "reactants-only"):
        end = lines.index("END PRODUCTS" if section == "products" else "END REACTANTS")
        while index < end:
            title, header = lines[index:index + 2]
            name = title[:18].strip()
            count, phase_index = int(header[:2]), int(header[50:52])
            stop = index + 2 + max(1, 3 * count)
            locator = f"data/thermo.inp lines {index + 1}-{stop}"
            if not name or count < 0 or phase_index < 0 or stop > end:
                raise ValueError(f"{locator}: invalid CEA record for {name!r}")
            composition = {}
            for k in range(10, 50, 8):
                symbol, abundance = header[k:k + 2].strip(), float(header[k + 2:k + 8])
                if symbol:
                    if symbol in composition or not math.isfinite(abundance):
                        raise ValueError(f"{locator}: invalid CEA composition for {name!r}")
                    composition[symbol] = abundance
                elif abundance:
                    raise ValueError(f"{locator}: unnamed CEA composition slot for {name!r}")
            record = {
                "nasa_name": name,
                "phase": "condensed" if phase_index else "gas",
                "cea_phase_index": phase_index,
                "source_section": section,
                "source_start_line": index + 1,
                "source_end_line": stop,
                "source_title_line": title,
                "source_metadata_line": header,
                "reference_date_code": header[3:9].strip(),
                "source_comment": title[18:].strip(),
                "locator": locator,
                "composition": composition,
                "charge_number": -composition.get("E", 0),
                "molar_mass_g_per_mol": float(header[52:65]),
            }
            enthalpy = float(header[65:80])
            if count:
                intervals, increment = nasa9_intervals(lines[index + 2:stop], locator)
                record.update(
                    formation_enthalpy_298_15_J_per_mol=enthalpy,
                    h298_15_minus_h0_J_per_mol=increment,
                    intervals=intervals,
                )
            else:
                point = lines[index + 2]
                if section != "reactants-only" or any(float(v) for v in point[11:22].split()) or point[22] != "0":
                    raise ValueError(f"{locator}: unexpected zero-interval record")
                record.update(assigned_temperature_K=float(point[:11]), assigned_enthalpy_J_per_mol=enthalpy, intervals=[])
            records.append(record)
            index = stop
        if index != end:
            raise ValueError(f"CEA {section} did not end on a record boundary")
        index += 1
    if index != len(lines):
        raise ValueError("unexpected data after END REACTANTS")
    return records


def json_bytes(value: dict, rows_key: str | None = None) -> bytes:
    if rows_key is None:
        return (json.dumps(value, indent=1, allow_nan=False) + "\n").encode()
    # One line per record keeps regenerated catalog diffs readable.
    header = json.dumps({**value, rows_key: []}, indent=2, allow_nan=False).removesuffix("[]\n}")
    rows = ",\n".join("    " + json.dumps(row, allow_nan=False) for row in value[rows_key])
    return f"{header}[\n{rows}\n  ]\n}}\n".encode()


def write_files(root: Path, files: dict[str, bytes]) -> None:
    for name, contents in files.items():
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(contents)


def toml_fields(values: dict) -> str:
    # These manifests use only strings, numbers and lists of strings.
    return "".join(f"{key} = {json.dumps(value, ensure_ascii=False)}\n" for key, value in values.items())


def catalog_files(
    document: dict, rows_key: str, dispositions: list[dict], assets: dict[str, bytes], sources: list[dict],
    origin: dict, packet_id: str, version: str,
) -> dict[str, bytes]:
    condensed = packet_id == CONDENSED_PACKET
    parameters = f"parameters/{'nasa9-condensed-records' if condensed else 'nasa9-records'}.json"
    ledger = "sources/row-disposition.csv"
    provenance = "provenance/source-origin.toml"
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(dispositions[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(dispositions)
    files = {parameters: json_bytes(document, rows_key), ledger: stream.getvalue().encode(), **assets}

    transformations = [
        "Verify the pinned input SHA-256 hashes and walk both CEA sections using Appendix C fixed-width fields.",
        "Use all source interval bounds and raw NASA9 coefficients. The Appendix D lower-bound substitutions are specific to gas version 1.",
        "Use the CEA phase index, not the display name, to classify records. Keep reactant-only gas rows in the ledger only.",
        "Keep all condensed rows, including repeated names, assigned-enthalpy rows, and rows with unusable source bounds.",
        "The two ledgers cover 2030 product records and 81 reactant-only records. The 80 reactant-only names include gas and condensed n-Butanol.",
    ]
    provenance_text = toml_fields({
        "provenance_kind": "source-record-provenance-v1", "schema_version": 1, "transformations": transformations,
        "recipe": "python3 data/tools/import_nasa9.py --catalog <pinned input directory>/thermo.inp <packet root>",
    })
    hashes = {path: hashlib.sha256(raw).hexdigest() for path, raw in files.items()}
    cea = next(source for source in sources if source["source_id"] == SOURCE_ID)
    for path, digest in hashes.items():
        filename = Path(path).name
        is_asset = path in assets
        provenance_text += "\n[[records]]\n" + toml_fields({
            "retained_path": path, "sha256": digest, **origin,
            "origin_path": filename if is_asset else "data/thermo.inp",
            "origin_sha256": cea[f"{Path(filename).stem.lower()}_sha256"] if is_asset else cea["file_sha256"],
        })
    files[provenance] = provenance_text.encode()
    hashes[provenance] = hashlib.sha256(files[provenance]).hexdigest()

    manifest = toml_fields({
        "schema_version": 2, "packet_id": packet_id, "packet_version": version,
        "title": "NASA CEA condensed thermochemistry" if condensed else "NASA CEA product ideal-gas thermochemistry",
        "description": (
            "Source records for condensed products and reactant-only entries, including assigned enthalpies and flagged source bounds. "
            "Record IDs combine the CEA display name and phase index. The payload describes calorics at the source pressure."
            if condensed else
            "NASA9 records for CEA gas products, with source boundaries and formation-reference constants at 1 bar. "
            "IDs use the CEA display names and preserve the 17 historical gas identifiers. The ledger also covers gas reactant-only rows."
        ),
        "license_or_use_basis": "Apache-2.0 from the pinned NASA CEA distribution. Upstream LICENSE and NOTICE are retained.",
        "tolerance_rationale": (
            "The source values are transcribed at their original precision. The catalog is for provenance and later qualification."
            if condensed else
            "Table B.1 and PAC99 joins check the overlapping historical records within 0.001 J/(mol K) for Cp and S and 1 J/mol for H. "
            "These are numerical checks, not an uncertainty claim for the source catalog."
        ),
    })
    for source in sources:
        manifest += "\n[[sources]]\n" + toml_fields(source)
    domain_id = "cea-condensed" if condensed else "cea-product-gas"
    pressure = "1 atm" if condensed else "1 bar"
    manifest += "\n[[domains]]\n" + toml_fields({
        "domain_id": domain_id, "kind": "source-interval",
        "description": f"Record-specific temperature bounds (K) and assigned temperatures where applicable, at the source pressure of {pressure}.",
    })
    units = {
        parameters: (
            "parameters", "application/json",
            ("Temperatures in K, pressure in Pa, molar mass in g/mol, and enthalpies in J/mol. "
             "NASA9 coefficients are in the source Kelvin convention for Cp/R, H/(RT), and S/R. "
             "Composition uses CEA atom counts per source formula unit, including signed electron count as E. "
             "Charge is in elementary charges. A printed zero enthalpy increment denotes unavailable source metadata."),
        ),
        ledger: ("source", "text/csv", "Source line numbers are 1-based and inclusive. Interval, phase and name counts are dimensionless."),
        provenance: ("provenance", "application/toml", "Source identity, hashes and transformation recipe."),
    }
    for path, digest in hashes.items():
        role, media_type, basis = units.get(path, ("source", "text/plain", "Verbatim license or attribution text."))
        refs = [SOURCE_ID]
        if path == parameters:
            refs.append(METHOD_ID)
            if condensed:
                refs.append("gordon-mcbride-cea-1996")
        manifest += "\n[[files]]\n" + toml_fields({
            "path": path, "role": role, "media_type": media_type, "sha256": digest,
            "source_refs": refs, "domain_refs": [domain_id], "units_basis": basis,
        })
    return {**files, "packet.toml": manifest.encode()}


def import_catalog(source: Path, packet_root: Path) -> None:
    config = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="utf-8"))
    historical = tomllib.loads((HISTORICAL_PACKET / "packet.toml").read_text(encoding="utf-8"))
    method, cea = historical["sources"]
    raw = checked_bytes(source, config["source_sha256"])
    if config["source_sha256"] != cea["file_sha256"]:
        raise ValueError("the importer and NASA CEA manifest must pin the same source bytes")
    assets = {
        f"sources/{name}.txt": checked_bytes(source.with_name(f"{name}.txt"), cea[f"{name.lower()}_sha256"])
        for name in ("LICENSE", "NOTICE")
    }
    origin = tomllib.loads((HISTORICAL_PACKET / "provenance/source-origin.toml").read_text(encoding="utf-8"))["records"][0]
    origin = {key: origin[key] for key in ("origin_repository", "origin_commit", "origin_tree")}
    aliases = {selection["name"]: key for key, selection in config["species"].items()}
    records = source_rows(raw)
    inventory = Counter(f"{r['source_section']}/{r['phase']}" for r in records)
    inventory["reactants-only/no-cp-fit"] = sum(not r["intervals"] for r in records)
    if inventory != config["catalog_inventory"]:
        raise ValueError(f"unexpected CEA inventory: {dict(inventory)}")
    name_counts = Counter(r["nasa_name"] for r in records)
    gases, condensed = [], []
    gas_ledger, condensed_ledger = [], []
    for record in records:
        name = record["nasa_name"]
        section, intervals = record["source_section"], record["intervals"]
        valid = all(0.0 < i["lower_K"] < i["upper_K"] < math.inf for i in intervals) and all(
            previous["upper_K"] == current["lower_K"] for previous, current in pairwise(intervals)
        )
        record_id = ""
        if record["phase"] == "condensed":
            record_id = f"{name}#{record['cea_phase_index']}"
            disposition = "retained-condensed-nasa9"
            if not intervals:
                disposition = "retained-condensed-assigned-enthalpy"
            elif not valid:
                disposition = "retained-condensed-invalid-bounds"
            condensed.append({"condensed_id": record_id, **record})
            ledger = condensed_ledger
        else:
            ledger = gas_ledger
            if section == "products":
                if not intervals or not valid:
                    raise ValueError(f"{record['locator']}: invalid product gas fit")
                record_id = aliases.get(name, name)
                gases.append({"species_id": record_id, **record})
                disposition = "imported-ideal-gas"
            else:
                disposition = "excluded-reactant-only" if intervals else "excluded-reactant-only-no-cp-fit"
        ledger.append({
            "source_start_line": record["source_start_line"], "source_end_line": record["source_end_line"],
            "source_section": section, "source_name": name, "source_date_code": record["reference_date_code"],
            "cea_phase_index": record["cea_phase_index"], "source_name_count": name_counts[name],
            "cp_interval_count": len(intervals), "disposition": disposition, "packet_record_id": record_id,
        })
    if len({r["species_id"] for r in gases}) != len(gases) or len({r["condensed_id"] for r in condensed}) != len(condensed):
        raise ValueError("duplicate record identifier")
    if not set(aliases.values()) <= {r["species_id"] for r in gases}:
        raise ValueError("missing historical gas identifier")

    cea = {**cea, "use_basis": "The 2021 CEA data file supplies all catalog rows, original interval bounds and reference metadata."}
    method = {**method, "use_basis": "Appendix C defines the NASA9 field layout and equations. Table B.1 and Appendix D are historical references. "
                                    "The source uses R = 8.314510 J/(mol K) and defines standard pressures of 1 bar for gases and "
                                    "1 atm for crystalline and liquid phases (printed p. 2)."}
    gas = gas_document(gases, SOURCE_ID, "Temperature bounds are exactly those in the pinned 2021 thermo.inp.")
    condensed_document = {
        "schema": "nasa-cea-condensed-thermochemistry",
        "schema_version": 1,
        "source_id": SOURCE_ID,
        "gas_constant_J_per_mol_K": gas["gas_constant_J_per_mol_K"],
        "standard_pressure_Pa": 101325.0,
        "coefficient_order": COEFFICIENT_ORDER,
        "reference_note": "NASA9 rows carry source formation enthalpy and H(298.15 K) - H(0) metadata. "
                          "For zero-interval reactants, the header instead carries an assigned enthalpy at one temperature.",
        "condensed_records": condensed,
    }
    rp1311 = config["assigned_enthalpy_source"]
    gas_files = catalog_files(gas, "species", gas_ledger, assets, [cea, method], origin, GAS_PACKET, "2")
    condensed_files = catalog_files(condensed_document, "condensed_records", condensed_ledger, assets, [cea, method, rp1311],
                                    origin, CONDENSED_PACKET, "1")
    write_files(packet_root / GAS_PACKET / "2", gas_files)
    write_files(packet_root / CONDENSED_PACKET / "1", condensed_files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--catalog", action="store_true", help="write the gas and condensed catalog versions")
    parser.add_argument("thermo_inp", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    (import_catalog if args.catalog else import_records)(args.thermo_inp, args.output)
