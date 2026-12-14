#!/usr/bin/env python3
"""Write data/docs/parameter-index.md: every packet in data/packet-locks.json, its current
(highest locked) version and intended use, and a component -> packet index. Run after a lock
change: .venv/bin/python data/tools/parameter_index.py > data/docs/parameter-index.md"""
from __future__ import annotations

import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from chemicals.identifiers import search_chemical
from qualification_inputs import PUBLIC_ARCHIVE, private_packet
from validate_packets import packet_fingerprint

DATA = Path(__file__).resolve().parents[1]


def archived_components() -> dict[str, list[str]]:
    if not PUBLIC_ARCHIVE:
        return {}
    # The catalog retains component membership but no parameter values for omitted packets.
    omitted = defaultdict(list)
    catalog = (DATA / "docs/parameter-index.md").read_text(encoding="utf-8")
    table = catalog.partition("\n## Components\n")[2].partition("\n## ")[0]
    for component, packets in re.findall(r"^\| `([^`]+)` \| (.+) \|$", table, re.MULTILINE):
        for ref in re.findall(r"`([^`]+)`", packets):
            if private_packet(ref):
                omitted[ref].append(component)
    return omitted


def validate_index(index: dict, locked: dict[str, list[str]]) -> None:
    if missing := [packet for packet in locked if not index["packets"].get(packet)]:
        raise SystemExit(f"D1: missing intended use for {sorted(missing)}")
    by_id = {}
    for field in ("component_ids", "cas", "inchikey"):
        seen = set()
        for row in index["species"]:
            values = row[field] if field == "component_ids" else [row[field]]
            for value in filter(None, values):
                if value in seen:
                    raise SystemExit(f"D2: duplicate {field} entry {value!r}")
                seen.add(value)
                if field == "component_ids":
                    by_id[value] = row

    present = {component for ids in omitted.values() for component in ids}
    for packet, versions in locked.items():
        for version in versions:
            for path in (DATA / "packets" / packet / version / "parameters").glob("*.json"):
                document = json.loads(path.read_text(encoding="utf-8"))
                if document.get("schema") != "epcsaft.parameters":
                    continue
                for record in document["components"]:
                    component = record["component_id"]
                    present.add(component)
                    location = f"{path.relative_to(DATA)}/{component}"
                    if component not in by_id:
                        raise SystemExit(f"D1: {location} has no species row")
                    row = by_id[component]
                    identifier = record.get("identifier", {})
                    cas = record.get("cas") or identifier.get("cas")
                    charge = record.get("fixed", {}).get("charge_number", {}).get("value", {}).get("magnitude")
                    if cas and cas != row["cas"]:
                        raise SystemExit(f"D3: {location} CAS {cas!r} != {row['cas']!r}")
                    if charge is not None and charge != row["charge"]:
                        raise SystemExit(f"D3: {location} charge {charge} != {row['charge']}")
                    if not cas:
                        label = record.get("name") or identifier.get("name") or component
                        names = (row["name"], row["iupac_name"], row["formula"], *row["synonyms"])
                        # Packet labels can differ by punctuation, as in iron(III) and iron-iii.
                        labels = {re.sub(r"[\W_]+", "", name.casefold()) for name in names if name}
                        # Association scheme suffixes in Pahlavanzadeh 2013 label parameterizations.
                        name = re.sub(r"_\d+[A-Z]$", "", label)
                        if re.sub(r"[\W_]+", "", name.casefold()) not in labels:
                            raise SystemExit(f"D3: {location} identity {label!r} != species {row['name']!r}")
    if stale := by_id.keys() - present:
        raise SystemExit(f"D2: component IDs absent from locked parameter documents: {sorted(stale)}")
    for row in index["species"]:
        if cas := row["cas"]:
            try:
                reference = search_chemical(cas)
            except ValueError as error:
                raise SystemExit(f"D4: {row['name']} CAS {cas}: {error}") from error
            if reference.CASs != cas or reference.charge != row["charge"] or (
                reference.InChI_key and reference.InChI_key != row["inchikey"]
            ):
                raise SystemExit(f"D4: {row['name']} CAS {cas} disagrees with chemicals on CAS, charge or InChIKey")


def components(packet: Path) -> list[str]:
    found: list[str] = []
    for path in sorted((packet / "parameters").glob("*")):
        if path.suffix == ".json":
            found += [item["component_id"] for item in json.loads(path.read_text(encoding="utf-8")).get("components", [])]
        elif path.suffix == ".csv" and path.name != "groups.csv":
            with path.open(encoding="utf-8") as stream:
                found += [row["component_id"] for row in csv.DictReader(stream)]
    return list(dict.fromkeys(found))


if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

locked: dict[str, list[str]] = defaultdict(list)
for lock in json.loads((DATA / "packet-locks.json").read_text(encoding="utf-8"))["packets"]:
    locked[lock["packet_id"]].append(lock["packet_version"])
    ref = f"{lock['packet_id']}/{lock['packet_version']}"
    if private_packet(ref) and not PUBLIC_ARCHIVE:
        packet = DATA / "packets" / ref
        if not (packet / "packet.toml").is_file():
            raise SystemExit(f"Missing locked packet {ref}")
        if packet_fingerprint(packet) != lock["packet_fingerprint"]:
            raise SystemExit(f"Fingerprint mismatch for locked packet {ref}")
index = json.loads((DATA / "packet-index.json").read_text(encoding="utf-8"))
omitted = archived_components()
validate_index(index, locked)

print("# Parameter index\n")
print("Generated by `data/tools/parameter_index.py` from `data/packet-locks.json` and `data/packet-index.json`; do not edit by hand.")
print("The current version of a packet is its highest locked version; the locks list every admitted")
print("version. Read one with `Parameters.from_json(\"data/packets/<packet>/<version>/parameters/parameters.json\",")
print("components=[...])`. Sets that share components give different results; compare them against")
print("observations (for example `hamer-wu-1972-aqueous-alkali-halides`) for the intended use.\n")
print("| packet | current | locked | intended use |\n|---|---|---|---|")
holders: dict[str, list[str]] = defaultdict(list)
thermal = []
for packet_id in sorted(locked):
    versions = sorted(locked[packet_id], key=int)
    print(f"| `{packet_id}` | {versions[-1]} | {', '.join(versions)} | {index['packets'][packet_id]} |")
    packet_ref = f"`{packet_id}/{versions[-1]}`"
    packet = DATA / "packets" / packet_id / versions[-1]
    for component in omitted.get(f"{packet_id}/{versions[-1]}") or components(packet):
        holders[component].append(packet_ref)
    for filename, form in (("nasa9-records.json", "NASA9"), ("ideal-gas-cp-polynomial-records.json", "Polynomial")):
        path = packet / "parameters" / filename
        if not path.is_file():
            continue
        document = json.loads(path.read_text(encoding="utf-8"))
        for species in document["species"]:
            intervals = species.get("intervals", [species])
            left, right = ("(", ")") if species.get("endpoint_inclusion") == "open" else ("[", "]")
            temperature = f"{left}{intervals[0]['lower_K']:g}, {intervals[-1]['upper_K']:g}{right}"
            pressure = f"{document['standard_pressure_Pa']:g}"
            enthalpy = species.get("formation_enthalpy_298_15_J_per_mol")
            formation = "—" if enthalpy is None else f"{enthalpy / 1000:.3f}"
            source = "; ".join(species[key] for key in ("locator", "reference_date_code", "source_comment") if key in species)
            thermal.append((f"`{species['species_id']}`", packet_ref, form, temperature, pressure, formation, source))
print("\n## Components\n\nCurrent packet versions whose parameter files hold the component.\n")
print("| component | packets |\n|---|---|")
for component in sorted(holders):
    print(f"| `{component}` | {', '.join(holders[component])} |")
print("\n## Ideal-gas thermal records\n")
print("Pass the packet's thermal JSON file to `ThermochemistryPacket`. A dash in the formation enthalpy column denotes a declared sensible-property reference.\n")
print("| species | packet | form | T (K) | p° (Pa) | ΔfH° at 298.15 K (kJ/mol) | source |\n|---|---|---|---|---|---|---|")
for row in sorted(thermal):
    print(f"| {' | '.join(row)} |")
