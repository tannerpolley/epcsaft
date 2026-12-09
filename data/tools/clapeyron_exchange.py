"""Exchange Clapeyron.jl typed PCSAFT CSV with the Engine's schema-1 document.

The pinned vanilla implementation uses bondvol * sigma_ij**3 with bondvol
dimensionless. Alternate volume bases require an explicit source declaration
and the same contact, single-segment diameter and association energy laws.
"""

import csv
import io
from itertools import combinations
from math import cbrt, pi
import re
from typing import Literal

from epcsaft import Parameters, Pure

from .association_volume import geometric_to_arithmetic_volume, rescale_volume
from .parameter_exchange import (
    ExchangeResult, Record, RejectedRow, account, coefficient, document, exchange_parameters, number, pair, pair_values,
    positive_association, provenance, require_keys, scalar,
)

VolumeBasis = Literal["sigma", "geometric-sigma", "d(T)", "m3"]
_HEADERS = {
    "like": "species DIPPR_Number Mw segment sigma epsilon n_H n_e n_e1 n_e2 SMILES source",
    "pair": "species1 SMILES1 species2 SMILES2 k l source",
    "assoc": "species1 SMILES1 site1 species2 SMILES2 site2 epsilon_assoc bondvol source",
}
_SITES = {"H": "donor", "e": "acceptor", "e1": "acceptor", "e2": "acceptor"}
_POINT = re.compile(r"epcsaft-association-at-K=([0-9.eE+\-]+)")


def _table(payload: str, kind: str, rejected: list[RejectedRow]) -> tuple[list[tuple[int, dict[str, str]]], float | None]:
    reader = csv.reader(io.StringIO(payload))
    title = next(reader, [])
    description = next(reader, [])
    fields = next(reader, [])
    if not title or title[0] != "Clapeyron Database File" or not description or not fields:
        raise ValueError(f"{kind}: expected a Clapeyron Database File preamble")
    types = {"like": {"like", "single"}, "pair": {"pair", "unlike"}, "assoc": {"assoc"}}[kind]
    model = description[0].split(maxsplit=1)[0] if description[0].strip() else ""
    if model not in {"PCSAFT", "PC-SAFT"}:
        raise ValueError(f"{kind}: unsupported Clapeyron model declaration {model!r}")
    declared = re.match(r"\S+\s*\[\s*csvtype\s*=\s*(\w+)\s*\]", description[0])
    legacy = {f"{model} {name.title()} Parameters" for name in types}
    if (declared and declared[1] not in types) or (not declared and description[0] not in legacy):
        raise ValueError(f"{kind}: wrong CSV type")
    fields = [field.strip().replace(" ", "_") for field in fields]
    allowed = set(_HEADERS[kind].split())
    if len(set(fields)) != len(fields) or set(fields) - allowed:
        raise ValueError(f"{kind}: unsupported columns {fields!r}")
    required = {
        "like": {"species", "Mw", "segment", "sigma", "epsilon"},
        "pair": {"species1", "species2"},
        "assoc": {"species1", "site1", "species2", "site2", "epsilon_assoc", "bondvol"},
    }[kind]
    if required - set(fields) or (kind == "pair" and not {"k", "l"}.intersection(fields)):
        raise ValueError(f"{kind}: missing required columns")
    rows = []
    while True:
        line = reader.line_num + 1
        raw = next(reader, None)
        if raw is None:
            break
        if not raw or not any(raw):
            continue
        row = dict(zip(fields, (value.strip() for value in raw)))
        if len(raw) != len(fields):
            rejected.append(RejectedRow(f"{kind}:{line}", _names(row, kind), "wrong number of columns",
                                        distinct=kind == "pair"))
        else:
            rows.append((line, row))
    match = _POINT.search(description[0])
    return rows, number(match[1], "association conversion T") if match else None


def _names(row: dict[str, str], kind: str) -> tuple[tuple[str, ...], ...]:
    fields = ("species",) if kind == "like" else ("species1", "species2")
    return tuple(tuple(row.get(field, "").split("~|~")) for field in fields)


def import_clapeyron(single_csv: str, pair_csv: str | None = None, assoc_csv: str | None = None, *,
                     source: str = "Clapeyron PCSAFT", volume_basis: VolumeBasis = "sigma",
                     at_temperature: float | None = None, mixing: str = "nocombining") -> ExchangeResult:
    """Import PCSAFT single/pair/assoc records in source component order.

    The temperature in kelvin is mandatory for d(T) conversion. Its diameter
    is the arithmetic mean of the two PC-SAFT effective diameters, with the
    same (1 - l_ij) correction applied to sigma_ij.
    """
    if mixing != "nocombining" or volume_basis not in {"sigma", "geometric-sigma", "d(T)", "m3"}:
        raise ValueError("unsupported association or mixing law")
    rejected: list[RejectedRow] = []
    raw_components, fixed_t = _table(single_csv, "like", rejected)
    raw_pairs, pair_t = _table(pair_csv, "pair", rejected) if pair_csv is not None else ([], None)
    raw_edges, edge_t = _table(assoc_csv, "assoc", rejected) if assoc_csv is not None else ([], None)
    temperatures = {t for t in (fixed_t, pair_t, edge_t, at_temperature) if t is not None}
    if any(not 0 < t < float("inf") for t in temperatures) or len(temperatures) > 1:
        raise ValueError("invalid or conflicting single-temperature labels")
    t = next(iter(temperatures), None)
    if volume_basis == "d(T)" and t is None:
        raise ValueError("d(T)^3 association conversion requires a single temperature, see #467")
    if not raw_components and not rejected:
        raise ValueError("empty Clapeyron PCSAFT single table")
    components: list[Record] = []
    pairs: list[Record] = []
    sites: list[Record] = []
    edges: list[Record] = []
    ids: dict[str, str] = {}
    sizes: dict[str, float] = {}
    segments: dict[str, float] = {}
    identifiers: dict[str, Record] = {}
    for line, row in raw_components:
        aliases, = _names(row, "like")
        with account(rejected, f"like:{line}", (aliases,)):
            cid = aliases[0]
            if len(aliases) != len(set(aliases)) or any(not name or name in ids for name in aliases):
                raise ValueError("duplicate or empty species name")
            identifier: Record = {"name": cid}
            if aliases[1:]:
                identifier["aliases"] = aliases[1:]
            if row.get("DIPPR_Number"):
                identifier["dippr_number"] = row["DIPPR_Number"]
            if row.get("SMILES"):
                identifier["smiles"] = row["SMILES"]
            prov = provenance(source, f"like:{line} {row.get('source', '')}".strip())
            size = number(row["sigma"], "sigma")
            segment = number(row["segment"], "segment")
            component: Record = {
                "component_id": cid, "identifier": identifier,
                "fixed": {
                    "molar_mass": {"value": {"magnitude": number(row["Mw"], "Mw") / 1000, "unit": "kg / mol"},
                                   "provenance": prov},
                    "charge_number": {"value": {"magnitude": 0, "unit": "elementary-charge"}, "provenance": prov},
                },
                "coefficients": [
                    coefficient(f"component/{cid}", family, value, unit, prov)
                    for family, value, unit in (
                        ("segment_count", segment, "dimensionless"),
                        ("segment_diameter", size, "angstrom"),
                        ("dispersion_energy_over_k", number(row["epsilon"], "epsilon"), "kelvin")
                    )
                ],
            }
            component_sites = []
            for label, role in _SITES.items():
                multiplicity = number(row.get(f"n_{label}") or 0, f"n_{label}")
                if multiplicity < 0 or not multiplicity.is_integer():
                    raise ValueError(f"invalid n_{label}")
                if multiplicity:
                    component_sites.append({"component_id": cid, "site_id": label, "site_role": role,
                                            "multiplicity": int(multiplicity), "provenance": prov})
            document(source, [component], [], component_sites, [])
            ids.update(dict.fromkeys(aliases, cid))
            identifiers[cid] = identifier
            sizes[cid], segments[cid] = size, segment
            components.append(component)
            sites.extend(component_sites)

    def endpoint_names(row: dict[str, str], kind: str) -> tuple[tuple[str, ...], ...]:
        return tuple(tuple(dict.fromkeys((*names, *(ids[name] for name in names if name in ids))))
                     for names in _names(row, kind))

    def endpoints(row: dict[str, str], names: tuple[tuple[str, ...], ...]) -> tuple[str, str, dict[str, str]]:
        found = []
        updates: dict[str, str] = {}
        for i, aliases in enumerate(names, 1):
            matches = {ids[name] for name in aliases if name in ids}
            if not matches:
                raise ValueError(f"unknown species {row[f'species{i}']!r}")
            if len(matches) != 1:
                raise ValueError(f"conflicting species aliases {row[f'species{i}']!r}")
            cid, = matches
            if smiles := row.get(f"SMILES{i}"):
                if identifiers[cid].get("smiles", updates.get(cid, smiles)) != smiles:
                    raise ValueError(f"conflicting SMILES for {cid}")
                updates[cid] = smiles
            found.append(cid)
        return found[0], found[1], updates

    chem_pairs: dict[frozenset[str], tuple[float, float, Record]] = {}
    for line, row in raw_pairs:
        names = endpoint_names(row, "pair")
        with account(rejected, f"pair:{line}", names, distinct=True):
            a, b, updates = endpoints(row, names)
            key = frozenset((a, b))
            if a == b or key in chem_pairs:
                raise ValueError("duplicate or self binary pair")
            k = number(row.get("k") or 0, "k")
            size_correction = number(row.get("l") or 0, "l")
            if size_correction >= 1:
                raise ValueError("l: size correction must be less than 1")
            chem_pairs[key] = k, size_correction, provenance(source, f"pair:{line} {row.get('source', '')}".strip())
            for cid, smiles in updates.items():
                identifiers[cid]["smiles"] = smiles
    diameters: dict[str, float] = {}
    if volume_basis == "d(T)" and t is not None and raw_edges and components:
        # The native packing coefficient at pure composition is N_A (pi/6) m d^3 in m³/mol.
        # This inverts the geometric factor only. The Engine evaluates the temperature law.
        for component in components:
            cid = component["component_id"]
            model = Pure(Parameters.from_mapping(document(source, [component], [], [], [])))
            packing = model._model.packing_fraction_coefficient(t, [1.0])
            diameters[cid] = cbrt(packing / (6.02214076e23 * pi / 6 * segments[cid])) * 1e10

    pair_refusals = [row for row in rejected if row.locator.startswith("pair:")]
    site_order = {(site["component_id"], site["site_id"]): i for i, site in enumerate(sites)}
    taken: set[frozenset[tuple[str, str]]] = set()
    for line, row in raw_edges:
        names = endpoint_names(row, "assoc")
        with account(rejected, f"assoc:{line}", names):
            a, b, updates = endpoints(row, names)
            ends = [(a, row["site1"]), (b, row["site2"])]
            if any(end not in site_order for end in ends):
                raise ValueError("unknown association site")
            key_ends = frozenset(ends)
            if key_ends in taken:
                raise ValueError("duplicate association edge")
            pair_key = frozenset((a, b))
            if a != b and pair_key not in chem_pairs:
                ga = {a, *identifiers[a].get("aliases", ())}
                gb = {b, *identifiers[b].get("aliases", ())}
                if any(refusal.applies_to(ga, gb) for refusal in pair_refusals):
                    raise ValueError(f"unresolved binary pair {a}/{b} for association conversion")
            sa, sb = sizes[a], sizes[b]
            size_correction = chem_pairs.get(pair_key, (0.0, 0.0, {}))[1]
            sigma = 0.5 * (sa + sb) * (1 - size_correction)
            if min(sa, sb, sigma) <= 0:
                raise ValueError("nonpositive segment size")
            volume = number(row["bondvol"], "bondvol")
            if volume_basis == "m3":
                volume /= (sigma * 1e-10) ** 3
            elif volume_basis == "geometric-sigma":
                volume = geometric_to_arithmetic_volume(volume, sa, sb)
            elif volume_basis == "d(T)":
                diameter = 0.5 * (diameters[a] + diameters[b]) * (1 - size_correction)
                volume = rescale_volume(volume, diameter, sigma)
            energy = number(row["epsilon_assoc"], "epsilon_assoc")
            positive_association(energy, volume)
            (a, la), (b, lb) = sorted(ends, key=site_order.__getitem__)
            prefix = f"association/{a}/{la}/{b}/{lb}"
            prov = provenance(source, f"assoc:{line} [{volume_basis}] {row.get('source', '')}".strip())
            edges.append({
                "endpoint_a": {"component_id": a, "site_id": la}, "endpoint_b": {"component_id": b, "site_id": lb},
                "energy_over_k": coefficient(prefix, "energy_over_k", energy, "kelvin", prov),
                "volume": coefficient(prefix, "volume", volume, "dimensionless", prov),
                "source": {"kind": "explicit", "provenance": [prov]},
            })
            taken.add(key_ends)
            for cid, smiles in updates.items():
                identifiers[cid]["smiles"] = smiles
    assoc_refusals = [row for row in rejected if row.locator.startswith("assoc:")]
    unresolved: set[frozenset[str]] = set()
    for a, b in combinations(sizes, 2):
        key = frozenset((a, b))
        ga = {a, *identifiers[a].get("aliases", ())}
        gb = {b, *identifiers[b].get("aliases", ())}
        if key not in chem_pairs and any(row.applies_to(ga, gb) for row in pair_refusals):
            unresolved.add(key)
            continue
        k, size_correction, prov = chem_pairs.get(key, (0.0, 0.0, provenance(source, "Clapeyron default k=l=0")))
        pairs.append(pair(a, b, k, size_correction, prov))
        if any(row.applies_to(ga, gb) for row in assoc_refusals):
            unresolved.add(key)
    params = document(source, components, pairs, sites, edges, at_temperature=t, unresolved=unresolved) if components else None
    return ExchangeResult(params, tuple(rejected))


def _csv(kind: str, rows: list[Record], temperature: float | None) -> str:
    output = io.StringIO()
    output.write("Clapeyron Database File\n")
    marker = "" if temperature is None else f" epcsaft-association-at-K={temperature!r}"
    output.write(f"PCSAFT [csvtype = {kind}]{marker}\n")
    names = _HEADERS[kind].split()
    fields = [name.replace("_", " ") if name == "DIPPR_Number" else name for name in names]
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(fields)
    writer.writerows([row.get(name, "") for name in names] for row in rows)
    return output.getvalue()


def export_clapeyron(params: Record, *, at_temperature: float | None = None) -> tuple[str, str, str]:
    """Export vanilla sigma³ CSV. A frozen d(T)³ conversion requires its exact T."""
    exchange_parameters(params, polar={"none"})
    if at_temperature is not None and not 0 < at_temperature < float("inf"):
        raise ValueError("invalid single-temperature label")
    for domain in params.get("domains", []):
        lo, hi = domain.get("temperature_min"), domain.get("temperature_max")
        if lo is not None or hi is not None:
            if lo != hi or at_temperature is None or at_temperature != lo:
                raise ValueError("cannot export a temperature-limited association law over a range, see #467")
    singles: dict[str, Record] = {}
    smiles: dict[str, str] = {}
    for component in params["components"]:
        cid = component["component_id"]
        ident = component.get("identifier", {"name": cid})
        require_keys(ident, "name aliases dippr_number smiles", f"{cid} identifier")
        if ident.get("name") != cid:
            raise ValueError(f"{cid}: component ID must match the Clapeyron primary name")
        values = {c["family"]: c for c in component["coefficients"]}
        require_keys(values, "segment_count segment_diameter dispersion_energy_over_k", cid)
        singles[cid] = {
            "species": "~|~".join([cid, *ident.get("aliases", [])]), "DIPPR_Number": ident.get("dippr_number", ""),
            "Mw": scalar(component["fixed"]["molar_mass"], "kg / mol") * 1000,
            "segment": scalar(values["segment_count"], "dimensionless"),
            "sigma": scalar(values["segment_diameter"], "angstrom"),
            "epsilon": scalar(values["dispersion_energy_over_k"], "kelvin"),
            "SMILES": ident.get("smiles", ""), **{f"n_{label}": 0 for label in _SITES},
        }
        smiles[cid] = ident.get("smiles", "")
    for site in params["topology"]["sites"]:
        cid, label = site["component_id"], site["site_id"]
        if label not in _SITES or site.get("site_role") != _SITES[label]:
            raise ValueError(f"{cid}/{label}: unsupported Clapeyron PCSAFT site")
        singles[cid][f"n_{label}"] = site["multiplicity"]

    def ends(a: str, b: str) -> Record:
        return {"species1": a, "species2": b, "SMILES1": smiles[a], "SMILES2": smiles[b]}

    pairs = []
    for row in params["pairs"]:
        k, size_correction = pair_values(row)
        pairs.append(ends(row["component_id_a"], row["component_id_b"]) | {"k": k, "l": size_correction})

    assoc = []
    for row in params["topology"]["edges"]:
        if row["source"]["kind"] != "explicit":
            raise ValueError("Clapeyron PCSAFT nocombining requires explicit edges")
        a, b = row["endpoint_a"], row["endpoint_b"]
        energy = scalar(row["energy_over_k"], "kelvin")
        volume = scalar(row["volume"], "dimensionless")
        positive_association(energy, volume)
        assoc.append(ends(a["component_id"], b["component_id"]) | {
            "site1": a["site_id"], "site2": b["site_id"],
            "epsilon_assoc": energy,
            "bondvol": volume,
        })
    return (_csv("like", list(singles.values()), at_temperature),
            _csv("pair", pairs, at_temperature), _csv("assoc", assoc, at_temperature))
