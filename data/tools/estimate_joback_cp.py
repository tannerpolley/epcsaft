#!/usr/bin/env python3
"""Emit a local schema-1 ideal-gas Cp estimate from Joback group counts or SMILES."""

import argparse
import csv
import json
from collections.abc import Mapping
from hashlib import sha256
from importlib import import_module
from math import comb, fsum, isfinite
from pathlib import Path

TABLE = Path(__file__).with_name("joback_cp_groups_v1.csv")
CITATION = "Joback & Reid (1987), Chem. Eng. Commun. 57, 233-243, DOI 10.1080/00986448708960487"
OFFSETS = (-37.93, 0.210, -3.91e-4, 2.06e-7)  # Eq. (9)
T_REF = 298.15  # K
P_REF = 100_000.0  # Pa
LOWER, UPPER = 298.0, 1000.0  # K, open in the Engine polynomial payload


class JobackRefusal(ValueError):
    """The requested estimate is outside the supported Joback input contract."""


def _fragment_smiles(smiles: str, rows: Mapping[str, dict[str, str]]) -> tuple[dict[str, int], str]:
    """Return a unique, complete partition of a supported neutral molecule."""
    try:
        chem = import_module("rdkit.Chem")
    except ImportError as exc:
        raise JobackRefusal("SMILES fragmentation requires RDKit") from exc

    smiles = smiles.strip()
    if not smiles or any(character.isspace() or not character.isprintable() for character in smiles):
        raise JobackRefusal("expected one nonempty SMILES without internal whitespace or control characters")
    options = chem.SmilesParserParams()
    options.parseName = False
    options.allowCXSMILES = False
    options.removeHs = False
    molecule = chem.MolFromSmiles(smiles, options)
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise JobackRefusal("expected a valid, nonempty SMILES")
    if any(atom.GetFormalCharge() for atom in molecule.GetAtoms()):
        raise JobackRefusal("charged atoms are unsupported")
    if len(chem.GetMolFrags(molecule)) != 1:
        raise JobackRefusal("disconnected fragments are unsupported")
    if any(atom.GetAtomicNum() not in {6, 8, 9, 17, 35, 53} or atom.GetIsotope()
           or atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()):
        raise JobackRefusal("unsupported element, explicit hydrogen atom, isotope or radical")
    allowed_bonds = {chem.BondType.SINGLE, chem.BondType.DOUBLE, chem.BondType.TRIPLE, chem.BondType.AROMATIC}
    if any(bond.GetBondType() not in allowed_bonds for bond in molecule.GetBonds()):
        raise JobackRefusal("unsupported bond type")
    rings = molecule.GetRingInfo().AtomRings()
    if len(rings) > 1 or any(molecule.GetAtomWithIdx(i).GetAtomicNum() != 6 for ring in rings for i in ring):
        raise JobackRefusal("only a single carbocyclic ring is supported")

    counts: dict[str, int] = {}
    covered: set[int] = set()
    for key, row in rows.items():
        if not row["smarts"]:
            continue
        query = chem.MolFromSmarts(row["smarts"])
        matches = {frozenset(match) for match in molecule.GetSubstructMatches(query, maxMatches=0)}
        for match in matches:
            if covered.intersection(match):
                raise JobackRefusal("overlapping Joback fragments")
            if sum(molecule.GetAtomWithIdx(i).GetTotalNumHs() for i in match) != int(row["hydrogens"]):
                raise JobackRefusal("Joback fragment hydrogen count disagrees with the molecule")
            covered.update(match)
        if matches:
            counts[key] = len(matches)
    if unmatched := set(range(molecule.GetNumAtoms())) - covered:
        raise JobackRefusal(f"unsupported Joback fragments at atom indices {sorted(unmatched)}")
    return counts, str(chem.rdBase.rdkitVersion)


def estimate_record(
    species_id: str,
    *,
    group_counts: Mapping[str, object] | None = None,
    smiles: str | None = None,
    reference: tuple[float, float, str] | None = None,
) -> dict[str, object]:
    """Build one polynomial payload with explicit sensible or supplied reference anchors."""
    if not species_id.strip():
        raise JobackRefusal("species ID must be nonempty")
    if (group_counts is None) == (smiles is None):
        raise JobackRefusal("supply exactly one of group counts or SMILES")
    table_bytes = TABLE.read_bytes()
    rows = {row["group_id"]: row for row in csv.DictReader(table_bytes.decode("utf-8").splitlines())}
    counts = group_counts
    source_input = {"kind": "explicit-group-counts"}
    if smiles is not None:
        fragments, rdkit_version = _fragment_smiles(smiles, rows)
        counts = fragments
        source_input = {"kind": "smiles", "smiles": smiles, "rdkit_version": rdkit_version}
    if not counts:
        raise JobackRefusal("group counts must be nonempty")
    groups: dict[str, int] = {}
    for key, value in counts.items():
        if key not in rows:
            raise JobackRefusal(f"unknown Joback group {key!r}")
        if not rows[key]["Cp_a"]:
            raise JobackRefusal(f"Joback group {key} has no published Cp coefficients")
        if type(value) is not int or value < 1:
            raise JobackRefusal(f"Joback group {key} requires a positive integer count")
        groups[key] = value
    groups = dict(sorted(groups.items(), key=lambda item: int(item[0])))

    try:
        raw = [
            fsum([offset, *(float(rows[key][column]) * count for key, count in groups.items())])
            for column, offset in zip(("Cp_a", "Cp_b", "Cp_c", "Cp_d"), OFFSETS, strict=True)
        ]
        # Translate ascending kelvin powers to ascending powers of (T - T_REF).
        centred = [
            fsum(raw[j] * comb(j, k) * T_REF ** (j - k) for j in range(k, len(raw)))
            for k in range(len(raw))
        ]
    except (OverflowError, ValueError) as exc:
        raise JobackRefusal("group counts exceed the numeric range of the polynomial") from exc
    if not all(isfinite(value) for value in centred):
        raise JobackRefusal("group counts exceed the numeric range of the polynomial")

    if reference is None:
        h_ref, s_ref = 0.0, 0.0
        basis = "Declared sensible H and S zero at 298.15 K and 1 bar; no formation enthalpy or entropy anchor is estimated"
    else:
        h_ref, s_ref, source = reference
        if not isfinite(h_ref) or not isfinite(s_ref) or not source.strip():
            raise JobackRefusal("supplied reference requires finite H and S and a source and basis")
        basis = f"Caller-supplied H and S at 298.15 K and 1 bar: {source}"

    return {
        "schema": "ideal-gas-cp-polynomial-records",
        "schema_version": 1,
        "source_id": "joback-reid-1987",
        "standard_pressure_Pa": P_REF,
        "coefficient_order": "ascending-centred-powers",
        "species": [{
            "species_id": species_id,
            "phase": "gas",
            "locator": f"{CITATION}; Eq. (9) and Table III",
            "source_coefficient_basis": "Cp in J/(mol K), ascending powers of T in K",
            "source_coefficients": raw,
            "coefficients": centred,
            "lower_K": LOWER,
            "upper_K": UPPER,
            "endpoint_inclusion": "open",
            "reference_temperature_K": T_REF,
            "reference_enthalpy_J_per_mol": h_ref,
            "reference_entropy_J_per_mol_K": s_ref,
            "reference_basis": basis,
            "provenance": {
                "kind": "estimated",
                "method": "Joback ideal-gas Cp",
                "estimator_version": 1,
                "group_table": TABLE.name,
                "group_table_sha256": sha256(table_bytes).hexdigest(),
                "group_counts": groups,
                "input": source_input,
                "reference_kind": "sensible" if reference is None else "caller-supplied",
            },
        }],
    }


def _unique_groups(pairs: list[tuple[str, object]]) -> dict[str, object]:
    groups: dict[str, object] = {}
    for key, value in pairs:
        if key in groups:
            raise JobackRefusal(f"duplicate Joback group {key!r}")
        groups[key] = value
    return groups


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species_id")
    parser.add_argument("output", type=Path, help="new ideal-gas-cp-polynomial-records.json path")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--groups", help='JSON object keyed by Joback group ID, e.g. {"1":2,"24":1}')
    inputs.add_argument("--smiles", help="SMILES for the RDKit-supported subset")
    parser.add_argument("--reference-h", type=float, help="supplied gas H at 298.15 K and 1 bar in J/mol")
    parser.add_argument("--reference-s", type=float, help="supplied gas S at 298.15 K and 1 bar in J/(mol K)")
    parser.add_argument("--reference-source", help="source and basis of the supplied H and S")
    args = parser.parse_args()
    try:
        groups = None if args.groups is None else json.loads(args.groups, object_pairs_hook=_unique_groups)
        if args.groups is not None and not isinstance(groups, dict):
            raise JobackRefusal("--groups requires a JSON object")
        reference = None
        if any(value is not None for value in (args.reference_h, args.reference_s, args.reference_source)):
            if None in (args.reference_h, args.reference_s, args.reference_source):
                raise JobackRefusal("supply --reference-h, --reference-s and --reference-source together")
            reference = (args.reference_h, args.reference_s, args.reference_source)
        payload = estimate_record(args.species_id, group_counts=groups, smiles=args.smiles, reference=reference)
        encoded = json.dumps(payload, indent=2, allow_nan=False) + "\n"
        with args.output.open("x", encoding="utf-8") as stream:
            stream.write(encoded)
    except (JobackRefusal, json.JSONDecodeError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
