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

from epcsaft import Mixture, Parameters, Pure

from .association_volume import geometric_to_arithmetic_volume, rescale_volume
from .parameter_exchange import (
    Record, coefficient, document, exchange_parameters, number, pair, pair_values, provenance, require_keys, scalar,
)

VolumeBasis = Literal["sigma", "geometric-sigma", "d(T)", "m3"]
_HEADERS = {
    "like": "species DIPPR_Number Mw segment sigma epsilon n_H n_e n_e1 n_e2 SMILES source",
    "pair": "species1 SMILES1 species2 SMILES2 k l source",
    "assoc": "species1 SMILES1 site1 species2 SMILES2 site2 epsilon_assoc bondvol source",
}
_SITES = {"H": "donor", "e": "acceptor", "e1": "acceptor", "e2": "acceptor"}
_POINT = re.compile(r"epcsaft-association-at-K=([0-9.eE+\-]+)")


def _table(payload: str, kind: str) -> tuple[list[dict[str, str]], float | None]:
    reader = csv.reader(io.StringIO(payload))
    title = next(reader, [])
    description = next(reader, [])
    fields = next(reader, [])
    if not title or title[0] != "Clapeyron Database File" or not description or not fields:
        raise ValueError(f"{kind}: expected a Clapeyron Database File preamble")
    declared = re.search(r"csvtype\s*=\s*(\w+)", description[0])
    types = {"like": {"like", "single"}, "pair": {"pair", "unlike"}, "assoc": {"assoc"}}[kind]
    legacy = {f"PCSAFT {name.title()} Parameters" for name in types}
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
    for row in reader:
        if not row or not any(row):
            continue
        if len(row) != len(fields):
            raise ValueError(f"{kind}:{reader.line_num}: wrong number of columns")
        rows.append(dict(zip(fields, (value.strip() for value in row), strict=True)))
    match = _POINT.search(description[0])
    return rows, number(match[1], "association conversion T") if match else None


def import_clapeyron(single_csv: str, pair_csv: str | None = None, assoc_csv: str | None = None, *,
                     source: str = "Clapeyron PCSAFT", volume_basis: VolumeBasis = "sigma",
                     at_temperature: float | None = None, mixing: str = "nocombining") -> Record:
    """Import PCSAFT single/pair/assoc records in source component order.

    The temperature in kelvin is mandatory for d(T) conversion. Its diameter
    is the arithmetic mean of the two PC-SAFT effective diameters, with the
    same (1 - l_ij) correction applied to sigma_ij.
    """
    if mixing != "nocombining" or volume_basis not in {"sigma", "geometric-sigma", "d(T)", "m3"}:
        raise ValueError("unsupported association or mixing law")
    raw_components, fixed_t = _table(single_csv, "like")
    raw_pairs, pair_t = _table(pair_csv, "pair") if pair_csv is not None else ([], None)
    raw_edges, edge_t = _table(assoc_csv, "assoc") if assoc_csv is not None else ([], None)
    temperatures = {t for t in (fixed_t, pair_t, edge_t, at_temperature) if t is not None}
    if any(not 0 < t < float("inf") for t in temperatures) or len(temperatures) > 1:
        raise ValueError("invalid or conflicting single-temperature labels")
    t = next(iter(temperatures), None)
    if volume_basis == "d(T)" and t is None:
        raise ValueError("d(T)^3 association conversion requires a single temperature, see #467")
    if not raw_components:
        raise ValueError("empty Clapeyron PCSAFT single table")
    components: list[Record] = []
    pairs: list[Record] = []
    sites: list[Record] = []
    edges: list[Record] = []
    ids: dict[str, str] = {}
    sizes: dict[str, float] = {}
    segments: dict[str, float] = {}
    identifiers: dict[str, Record] = {}
    for line, row in enumerate(raw_components, 4):
        names = row["species"].split("~|~")
        cid = names[0]
        if len(names) != len(set(names)) or any(not name or name in ids for name in names):
            raise ValueError(f"like:{line}: duplicate or empty species name")
        ids.update(dict.fromkeys(names, cid))
        identifier: Record = {"name": cid}
        identifiers[cid] = identifier
        if names[1:]:
            identifier["aliases"] = names[1:]
        if row.get("DIPPR_Number"):
            identifier["dippr_number"] = row["DIPPR_Number"]
        if row.get("SMILES"):
            identifier["smiles"] = row["SMILES"]
        prov = provenance(source, f"like:{line} {row.get('source', '')}".strip())
        sizes[cid] = number(row["sigma"], "sigma")
        segments[cid] = number(row["segment"], "segment")
        components.append({
            "component_id": cid, "identifier": identifier,
            "fixed": {
                "molar_mass": {"value": {"magnitude": number(row["Mw"], "Mw") / 1000, "unit": "kg / mol"},
                               "provenance": prov},
                "charge_number": {"value": {"magnitude": 0, "unit": "elementary-charge"}, "provenance": prov},
            },
            "coefficients": [
                coefficient(f"component/{cid}", family, value, unit, prov)
                for family, value, unit in (
                    ("segment_count", segments[cid], "dimensionless"),
                    ("segment_diameter", sizes[cid], "angstrom"),
                    ("dispersion_energy_over_k", number(row["epsilon"], "epsilon"), "kelvin")
                )
            ],
        })
        for label, role in _SITES.items():
            multiplicity = number(row.get(f"n_{label}") or 0, f"n_{label}")
            if multiplicity < 0 or not multiplicity.is_integer():
                raise ValueError(f"like:{line}: invalid n_{label}")
            if multiplicity:
                sites.append({"component_id": cid, "site_id": label, "site_role": role,
                              "multiplicity": int(multiplicity), "provenance": prov})

    def endpoints(row: dict[str, str], where: str) -> tuple[str, str]:
        found = []
        for i in (1, 2):
            name = row[f"species{i}"]
            if name not in ids:
                raise ValueError(f"{where}: unknown species {name!r}")
            cid = ids[name]
            if smiles := row.get(f"SMILES{i}"):
                if identifiers[cid].setdefault("smiles", smiles) != smiles:
                    raise ValueError(f"{where}: conflicting SMILES for {cid}")
            found.append(cid)
        return found[0], found[1]

    chem_pairs: dict[frozenset[str], tuple[float, float, Record]] = {}
    for line, row in enumerate(raw_pairs, 4):
        a, b = endpoints(row, f"pair:{line}")
        key = frozenset((a, b))
        if a == b or key in chem_pairs:
            raise ValueError(f"pair:{line}: duplicate or self binary pair")
        chem_pairs[key] = (number(row.get("k") or 0, "k"), number(row.get("l") or 0, "l"),
                           provenance(source, f"pair:{line} {row.get('source', '')}".strip()))
    for a, b in combinations(sizes, 2):
        k, size_correction, prov = chem_pairs.get(frozenset((a, b)), (0.0, 0.0, provenance(source, "Clapeyron default k=l=0")))
        pairs.append(pair(a, b, k, size_correction, prov))
    diameters: dict[str, float] = {}
    if volume_basis == "d(T)" and t is not None and raw_edges:
        # The native packing coefficient at pure composition is N_A (pi/6) m d^3 in m³/mol.
        # This inverts the geometric factor only. The Engine evaluates the temperature law.
        params = Parameters.from_mapping(document(source, components, pairs, [], []))
        model = Pure(params) if len(components) == 1 else Mixture(params)
        for i, cid in enumerate(model.component_ids):
            pure_composition = [float(j == i) for j in range(len(components))]
            packing = model._model.packing_fraction_coefficient(t, pure_composition)
            diameters[cid] = cbrt(packing / (6.02214076e23 * pi / 6 * segments[cid])) * 1e10

    site_order = {(site["component_id"], site["site_id"]): i for i, site in enumerate(sites)}
    taken: set[frozenset[tuple[str, str]]] = set()
    for line, row in enumerate(raw_edges, 4):
        a, b = endpoints(row, f"assoc:{line}")
        ends = [(a, row["site1"]), (b, row["site2"])]
        if any(end not in site_order for end in ends):
            raise ValueError(f"assoc:{line}: unknown association site")
        key_ends = frozenset(ends)
        if key_ends in taken:
            raise ValueError(f"assoc:{line}: duplicate association edge")
        taken.add(key_ends)
        sa, sb = sizes[a], sizes[b]
        size_correction = chem_pairs.get(frozenset((a, b)), (0.0, 0.0, {}))[1]
        sigma = 0.5 * (sa + sb) * (1 - size_correction)
        if min(sa, sb, sigma) <= 0:
            raise ValueError(f"assoc:{line}: nonpositive segment size")
        volume = number(row["bondvol"], "bondvol")
        if volume_basis == "m3":
            volume /= (sigma * 1e-10) ** 3
        elif volume_basis == "geometric-sigma":
            volume = geometric_to_arithmetic_volume(volume, sa, sb)
        elif volume_basis == "d(T)":
            diameter = 0.5 * (diameters[a] + diameters[b]) * (1 - size_correction)
            volume = rescale_volume(volume, diameter, sigma)
        energy = number(row["epsilon_assoc"], "epsilon_assoc")
        if min(energy, volume) <= 0:
            raise ValueError(f"assoc:{line}: explicit association energy and volume must be positive")
        (a, la), (b, lb) = sorted(ends, key=site_order.__getitem__)
        prefix = f"association/{a}/{la}/{b}/{lb}"
        prov = provenance(source, f"assoc:{line} [{volume_basis}] {row.get('source', '')}".strip())
        edges.append({
            "endpoint_a": {"component_id": a, "site_id": la}, "endpoint_b": {"component_id": b, "site_id": lb},
            "energy_over_k": coefficient(prefix, "energy_over_k", energy, "kelvin", prov),
            "volume": coefficient(prefix, "volume", volume, "dimensionless", prov),
            "source": {"kind": "explicit", "provenance": [prov]},
        })
    return document(source, components, pairs, sites, edges, at_temperature=t)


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
        assoc.append(ends(a["component_id"], b["component_id"]) | {
            "site1": a["site_id"], "site2": b["site_id"],
            "epsilon_assoc": scalar(row["energy_over_k"], "kelvin"),
            "bondvol": scalar(row["volume"], "dimensionless"),
        })
    return (_csv("like", list(singles.values()), at_temperature),
            _csv("pair", pairs, at_temperature), _csv("assoc", assoc, at_temperature))
