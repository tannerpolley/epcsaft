"""Materialize a locked homogeneous group table as an explicit PC-SAFT document."""

import argparse
import csv
import json
import math
import tomllib
from copy import deepcopy
from decimal import Decimal
from itertools import combinations, product
from pathlib import Path

from engine.tools.stage_bundled_packets import selected_locks

from .association_volume import geometric_to_arithmetic_volume
from .import_feos import Refused, edge, pure, rule as combining_rule
from .parameter_exchange import Record, document, pair, provenance, require_keys
from .validate_packets import ROOT, packet_fingerprint, sha256, validate_packet

RULES = {
    "feos-sauer2014-homo": "sauer2014",
    "feos-rehner2023-homo": "rehner2023",
    "tihic2008": "tihic2008",
    "nguyen-thi2005": "nguyen-thi2005",
}


def _table(table: str, root: Path) -> tuple[Record, Record, dict[frozenset[str], float]]:
    ref = f"{table}/1"
    folder = root / "packets" / ref
    manifest = folder / "packet.toml"
    if errors := validate_packet(manifest):
        raise ValueError("\n".join(errors))
    fingerprint = packet_fingerprint(folder)
    locks = selected_locks(root, {ref: {"packet_fingerprint": fingerprint}})
    packet = tomllib.loads(manifest.read_text(encoding="utf-8"))
    trace = {
        **locks["packets"][0], "repository": locks["repository"], "packet": ref,
        "files": {"packet.toml": sha256(manifest), **{row["path"]: row["sha256"] for row in packet["files"]}},
        "sources": packet["sources"], "use_basis": packet["license_or_use_basis"],
    }
    params = folder / "parameters"
    binary = {}
    if table.startswith("feos-"):
        rows = json.loads((params / "groups.json").read_text(encoding="utf-8"),
                          parse_float=Decimal, parse_int=Decimal)["records"]
        if table == "feos-rehner2023-homo":
            for row in json.loads((params / "binary.json").read_text(encoding="utf-8"))["records"]:
                binary[frozenset((row["id1"], row["id2"]))] = row["k_ij"]
    else:
        with (params / "groups.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
    groups = {row["identifier"]: row for row in rows}
    if len(groups) != len(rows):
        raise ValueError(f"{ref}: duplicate group identifier")
    return trace, groups, binary


def _molecule(rule: str, spec: Record, groups: Record) -> Record:
    fields = {"rehner2023": "phi", "sauer2014": ""}.get(rule, "molar_mass_kg_per_mol")
    require_keys(spec, f"group_counts {fields}", rule)
    counts = spec.get("group_counts")
    if not isinstance(counts, dict) or not counts:
        raise ValueError("supply nonempty group_counts")
    for group, n in counts.items():
        if group not in groups:
            raise ValueError(f"{rule}: unknown group {group!r}")
        if type(n) is not int or n <= 0:
            raise ValueError(f"{group}: expected a positive integer group count")
    rows = [(groups[g], n) for g, n in counts.items()]

    def total(field: str) -> Decimal:
        return sum((Decimal(row[field]) * n for row, n in rows), Decimal(0))

    result: Record = {}
    if rule in ("sauer2014", "rehner2023"):
        if rule == "rehner2023" and (isinstance(spec.get("phi"), bool) or spec.get("phi") != 1):
            raise ValueError("Rehner requires explicit phi = 1 for each component")
        special = [(row, n) for row, n in rows if row.get("mu") or row.get("association_sites")]
        if sum(n for _, n in special) > 1:
            raise ValueError("at most one polar or associating group per molecule")
        if special:
            row = special[0][0]
            result.update({key: row[key] for key in ("mu", "association_sites") if key in row})
        result["molarweight"] = total("molarweight")
        m = total("m")
        volume = sum(n * row["m"] * row["sigma"] ** 3 for row, n in rows)
        energy = sum(n * row["m"] * row["epsilon_k"] for row, n in rows)
    else:
        mass = spec.get("molar_mass_kg_per_mol")
        if type(mass) not in (int, float) or not math.isfinite(mass) or mass <= 0:
            raise ValueError("supply positive molar_mass_kg_per_mol for printed tables")
        result["molarweight"] = Decimal(str(mass)) * 1000
        if rule == "nguyen-thi2005":
            if counts.get("CH3") != 2 or counts.keys() - {"CH3", "CH2"}:
                raise ValueError("Nguyen Thi permits only n-alkanes with two CH3 ends")
            n = sum(counts.values())
            return dict(result, m=total("R"), sigma=total("sigma") / n,
                        epsilon_k=(sum(Decimal(r["epsilon_k"]).ln() * k for r, k in rows) / n).exp())
        if not any(row["order"] == "1" for row, _ in rows):
            raise ValueError("Tihić corrections require first-order groups")
        m, volume, energy = (total(field) for field in ("m", "m_sigma3", "m_epsilon_k"))
    # Both Tihić corrections and the FeOs quaternary carbon can be signed.
    if min(m, volume, energy) <= 0:
        raise ValueError(f"{rule}: nonpositive molecular total after signed contributions")
    return dict(result, m=m, sigma=Decimal(math.cbrt(volume / m)), epsilon_k=energy / m)


def estimate_parameters(table: str, rule: str, components: Record, *, root: Path = ROOT) -> Record:
    """Return an Engine Parameters mapping in input order. Root contains packets and packet-locks.json."""
    if table in ("feos-sauer2014-hetero", "feos-rehner2023-hetero"):
        raise ValueError("heterosegmented tables are packet-only and require explicit bonds")
    if table not in RULES or RULES[table] != rule:
        raise ValueError(f"unsupported table/rule combination {table!r}/{rule!r}")
    if not isinstance(components, dict) or not components:
        raise ValueError("supply components keyed by component ID")
    if rule == "tihic2008" and len(components) != 1:
        raise ValueError("Tihić sPC-SAFT estimates are pure-component only")
    trace, groups, binary = _table(table, root)
    molecules = {}
    for cid, spec in components.items():
        if not isinstance(cid, str) or not cid.strip() or not isinstance(spec, dict):
            raise ValueError("expected nonempty component ID and group declaration")
        molecules[cid] = _molecule(rule, spec, groups)
    trace.update(kind="estimated", rule=rule, source_model="sPC-SAFT" if rule == "tihic2008" else "PC-SAFT",
                 components=list(components), inputs=deepcopy(components), group_pairs=[])
    source = trace["packet"]
    polar = any(row.get("mu") for row in molecules.values())
    records, sites, edges, pairs = [], [], [], []
    association = {}
    sizes = {}
    for cid, row in molecules.items():
        if row.get("association_sites"):
            site, = row["association_sites"]
            association[cid] = site
            if not site.get("na"):
                # Rehner acceptor strengths supply cross edges only, never a self edge.
                row["association_sites"] = [{"nb": site["nb"]}]
        try:
            component, own_sites, own_edges, sizes[cid] = pure(
                dict(row, identifier={"name": cid}), f"estimated {rule}/{cid}", source, polar)
        except Refused as error:
            raise ValueError(f"{cid}: {error}") from error
        for item in (*component["fixed"].values(), *component["coefficients"], *own_sites):
            item["provenance"]["kind"] = "estimated"
        for own in own_edges:
            own["source"]["provenance"][0]["kind"] = "estimated"
        if "molar_mass_kg_per_mol" in components[cid]:
            component["fixed"]["molar_mass"]["provenance"].update(
                kind="caller-supplied", locator="caller molar_mass_kg_per_mol")
        if cid in association and not own_edges:
            own_sites[0]["provenance"]["cross_only"] = {
                key: float(association[cid][key]) for key in ("kappa_ab", "epsilon_k_ab")
            }
        records.append(component)
        sites.extend(own_sites)
        edges.extend(own_edges)

    for a, b in combinations(components, 2):
        left, right = (components[c]["group_counts"] for c in (a, b))
        weighted = []
        for i, j in product(left, right):
            key = frozenset((i, j))
            k = binary.get(key, 0.0)
            origin = "parameters/binary.json" if key in binary else (
                "Sauer Eq. 16 zero" if rule == "sauer2014" else "unlisted group pair, zero correction")
            trace["group_pairs"].append(dict(component_id_a=a, component_id_b=b, group_a=i, group_b=j,
                                             k_ij=k, origin=origin))
            weighted.append(left[i] * right[j] * k)
        kij = math.fsum(weighted) / (sum(left.values()) * sum(right.values()))
        prov = provenance(source, f"estimated {rule}/{a}/{b}, count-weighted k_ij, l_ij=0")
        prov["kind"] = "estimated"
        pairs.append(pair(a, b, kij, 0.0, prov))
        if a not in association or b not in association:
            continue
        for donor, acceptor in ((a, b), (b, a)):
            first, second = association[donor], association[acceptor]
            if not first.get("na"):
                continue
            if second.get("na"):
                edges.append(combining_rule(donor, acceptor, dict(prov, locator="FeOs combining rule")))
            else:
                energy = (first["epsilon_k_ab"] + second["epsilon_k_ab"]) / 2
                volume = geometric_to_arithmetic_volume(
                    math.sqrt(first["kappa_ab"] * second["kappa_ab"]), sizes[a], sizes[b])
                edges.append(edge(donor, acceptor, energy, volume,
                                  dict(prov, locator="FeOs cross-only acceptor, geometric to arithmetic volume")))

    result = document(source, records, pairs, sites, edges, polar="dipole-dipole" if polar else "none")
    result["materialization"] = [trace]
    citation = " / ".join(s["citation"] for s in trace["sources"])
    result["sources"][0].update(kind="estimated", citation=citation, use_basis=trace["use_basis"])
    for family in result["model_families"]:
        if family["choice"] == "general-site":
            family["association_volume_scale"] = "sigma-cubed"
    return result


def _unique(items: list[tuple[str, object]]) -> Record:
    record = dict(items)
    if len(record) != len(items):
        raise ValueError("duplicate JSON key in component declaration")
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table")
    parser.add_argument("rule")
    parser.add_argument("components", type=Path, help="JSON object keyed by component ID")
    parser.add_argument("output", type=Path, help="new Parameters JSON file")
    args = parser.parse_args()
    try:
        specs = json.loads(args.components.read_text(encoding="utf-8"), object_pairs_hook=_unique)
        result = estimate_parameters(args.table, args.rule, specs)
        encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with args.output.open("x", encoding="utf-8") as stream:
            stream.write(encoded)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
