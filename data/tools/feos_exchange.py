"""Exchange the flat FeOs PC-SAFT pure and binary JSON record arrays.

FeOs uses Å, K, g/mol, Debye and Debye Å. Binary k_ij modifies dispersion
energy via (1 - k_ij). This PC-SAFT profile has no l_ij. Rehner's explicit
cross volume uses the geometric size while the Engine explicit edge uses
the arithmetic size. FeOs's default self-derived pairs use Wolbach–Sandler.
"""

from decimal import Decimal
from itertools import combinations
import json

from .association_volume import geometric_to_arithmetic_volume
from .import_feos import Refused, edge, pure, rule
from .parameter_exchange import (
    Record, coefficient, document, exchange_parameters, number, pair, pair_values, provenance, require_keys, scalar,
)


def _records(payload: str) -> list[Record]:
    def object_pairs(items: list[tuple[str, object]]) -> Record:
        result = dict(items)
        if len(result) != len(items):
            raise ValueError("duplicate FeOs JSON member")
        return result

    data = json.loads(payload, parse_float=Decimal, parse_int=Decimal, object_pairs_hook=object_pairs)
    if not isinstance(data, list) or any(not isinstance(item, dict) for item in data):
        raise ValueError("expected a FeOs JSON record array")
    return data


def import_feos(pure_json: str, binary_json: str = "[]", *, source: str = "FeOs PC-SAFT") -> Record:
    records = _records(pure_json)
    if not records:
        raise ValueError("empty FeOs pure record array")
    polar = {field for field in ("mu", "q") if any(field in record for record in records)}
    if len(polar) > 1:
        raise ValueError("combined dipole/quadrupole FeOs law is unsupported")
    components: list[Record] = []
    sites: list[Record] = []
    edges: list[Record] = []
    self_edges: set[str] = set()
    sizes: dict[str, float] = {}
    identities: dict[tuple[str, str], str] = {}
    for index, record in enumerate(records):
        locator = f"pure[{index}]"
        try:
            identifier = record["identifier"]
            cid = identifier["name"]
            if not isinstance(cid, str) or not cid or cid in sizes:
                raise ValueError("invalid or duplicate component name")
            if "mu" in record and number(record["mu"], "mu") < 0:
                raise ValueError("negative dipole moment")
            component, component_sites, own, sizes[cid] = pure(
                {k: v for k, v in record.items() if k != "q"}, locator, source, "mu" in polar
            )
            if "q" in polar:
                q = number(record.get("q", 0), "q")
                if q < 0:
                    raise ValueError("negative quadrupole moment")
                for family, value, unit in (
                    ("quadrupole_moment", q, "debye * angstrom"), ("quadrupole_count", float(q > 0), "dimensionless")
                ):
                    component["coefficients"].append(coefficient(f"component/{cid}", family, value, unit,
                                                                 provenance(source, f"{locator}.q")))
            for key, label in identifier.items():
                if label and not isinstance(label, str):
                    raise ValueError(f"invalid identifier {key}")
                if label:
                    identity = (key, label)
                    # Only a consistently identifying key may resolve a binary endpoint.
                    identities[identity] = cid if identity not in identities else ""
        except (Refused, KeyError, TypeError, ArithmeticError, ValueError) as error:
            raise ValueError(f"{locator}: {error}") from error
        components.append(component)
        sites.extend(component_sites)
        edges.extend(own)
        if own:
            self_edges.add(cid)

    def resolve(identifier: Record) -> str:
        matches = {identities[key, label] for key, label in identifier.items() if (key, label) in identities}
        matches.discard("")
        if len(matches) != 1:
            raise ValueError(f"unknown or ambiguous FeOs binary endpoint {identifier!r}")
        cid, = matches
        retained = next(item["identifier"] for item in components if item["component_id"] == cid)
        if any(key in retained and retained[key] != label for key, label in identifier.items() if label):
            raise ValueError(f"conflicting FeOs binary endpoint {identifier!r}")
        return cid

    binaries: dict[frozenset[str], tuple[Record, Record]] = {}
    for index, row in enumerate(_records(binary_json)):
        locator = f"binary[{index}]"
        require_keys(row, "id1 id2 k_ij association_sites", locator)
        a, b = (resolve(row[key]) for key in ("id1", "id2"))
        key = frozenset((a, b))
        if a == b or key in binaries:
            raise ValueError(f"{locator}: duplicate or self binary pair")
        binaries[key] = row, provenance(source, locator)

    pairs: list[Record] = []
    labels = {(site["component_id"], site["site_id"]) for site in sites}
    for a, b in combinations(sizes, 2):
        row, prov = binaries.get(frozenset((a, b)), ({}, provenance(source, "FeOs default k_ij=0")))
        pairs.append(pair(a, b, number(row.get("k_ij", 0), "k_ij"), 0.0, prov))
        donors = [(i, j) for i, j in ((a, b), (b, a)) if (i, "a") in labels and (j, "b") in labels]
        if "association_sites" in row:
            cross = row["association_sites"]
            if (len(cross) != 1 or not donors or
                    set(cross[0]) != {"kappa_ab", "epsilon_k_ab"}):
                raise ValueError(f"{prov['locator']}: unsupported cross-association site record")
            energy = number(cross[0]["epsilon_k_ab"], "epsilon_k_ab")
            volume = number(cross[0]["kappa_ab"], "kappa_ab")
            if min(energy, volume) <= 0:
                raise ValueError(f"{prov['locator']}: nonpositive cross-association parameter")
            edges.extend(edge(i, j, energy, geometric_to_arithmetic_volume(volume, sizes[i], sizes[j]), prov) for i, j in donors)
        elif {a, b} <= self_edges:
            edges.extend(rule(i, j, prov) for i, j in donors)
    choice = {"mu": "dipole-dipole", "q": "quadrupole-quadrupole"}
    return document(source, components, pairs, sites, edges, polar=choice[next(iter(polar))] if polar else "none")


def export_feos(params: Record) -> tuple[str, str]:
    """Return pure and binary JSON arrays or refuse a law FeOs cannot represent."""
    exchange_parameters(params, polar={"none", "dipole-dipole", "quadrupole-quadrupole"})
    if any("temperature_min" in d or "temperature_max" in d for d in params.get("domains", [])):
        raise ValueError("FeOs JSON cannot label a temperature-limited association mapping, see #467")
    rows: dict[str, Record] = {}
    for component in params["components"]:
        cid = component["component_id"]
        identifier = component.get("identifier", {"name": cid})
        if identifier.get("name") != cid:
            raise ValueError(f"{cid}: FeOs export requires the component ID to match its name")
        values = {c["family"]: c for c in component["coefficients"]}
        row = rows[cid] = {
            "identifier": identifier,
            "molarweight": scalar(component["fixed"]["molar_mass"], "kg / mol") * 1000,
            "m": scalar(values.pop("segment_count"), "dimensionless"),
            "sigma": scalar(values.pop("segment_diameter"), "angstrom"),
            "epsilon_k": scalar(values.pop("dispersion_energy_over_k"), "kelvin"),
        }
        for stem, unit, field in (("dipole", "debye", "mu"), ("quadrupole", "debye * angstrom", "q")):
            if f"{stem}_moment" in values:
                moment = scalar(values.pop(f"{stem}_moment"), unit)
                if scalar(values.pop(f"{stem}_count"), "dimensionless") != int(moment > 0):
                    raise ValueError(f"{cid}: FeOs requires one active moment per molecule")
                row[field] = moment
        require_keys(values, "", f"{cid} component coefficients")
    labels: dict[str, dict[str, int]] = {cid: {} for cid in rows}
    for site in params["topology"]["sites"]:
        cid, label = site["component_id"], site["site_id"]
        if label not in {"a", "b"} or site.get("site_role") != {"a": "donor", "b": "acceptor"}[label]:
            raise ValueError(f"{cid}/{label}: unsupported FeOs site topology")
        labels[cid][label] = site["multiplicity"]

    active: dict[tuple[str, str], tuple[float, float] | None] = {}
    for item in params["topology"]["edges"]:
        a, b = item["endpoint_a"], item["endpoint_b"]
        if a["site_id"] == "b":
            a, b = b, a
        if (a["site_id"], b["site_id"]) != ("a", "b"):
            raise ValueError("unsupported FeOs association endpoints")
        key = (a["component_id"], b["component_id"])
        kind = item["source"]["kind"]
        if kind == "explicit":
            active[key] = scalar(item["energy_over_k"], "kelvin"), scalar(item["volume"], "dimensionless")
        elif (kind == "combining-rule" and key[0] != key[1] and "volume_correction" not in item and
              item["source"]["rule_id"] == "wolbach-sandler" and
              item["source"]["inputs"] == rule(*key, {})["source"]["inputs"]):
            active[key] = None
        else:
            raise ValueError("unsupported FeOs association combining law")
    for cid, sites in labels.items():
        if sites:
            self_pair = active.get((cid, cid))
            if bool(self_pair) != (set(sites) == {"a", "b"}):
                raise ValueError(f"{cid}: unsupported FeOs self-association topology")
            site_record = {f"n{label}": count for label, count in sites.items()}
            rows[cid]["association_sites"] = [site_record | (
                {"epsilon_k_ab": self_pair[0], "kappa_ab": self_pair[1]} if self_pair is not None else {}
            )]

    binary: list[Record] = []
    for param in params["pairs"]:
        a, b = param["component_id_a"], param["component_id_b"]
        k, size_correction = pair_values(param)
        if size_correction:
            raise ValueError("FeOs PC-SAFT does not represent l_ij")
        row = {"id1": rows[a]["identifier"], "id2": rows[b]["identifier"], "k_ij": k}
        donors = [(i, j) for i, j in ((a, b), (b, a)) if "a" in labels[i] and "b" in labels[j]]
        cross = [active.get(key) for key in donors]
        if any(value is not None for value in cross):
            first = cross[0]
            if first is None or any(value != first for value in cross):
                raise ValueError(f"{a}/{b}: FeOs requires one common donor–acceptor cross record")
            energy, volume = first
            row["association_sites"] = [{"epsilon_k_ab": energy,
                                         "kappa_ab": volume / geometric_to_arithmetic_volume(1, rows[a]["sigma"], rows[b]["sigma"])}]
        elif {(a, a), (b, b)} <= active.keys() and any(key not in active for key in donors):
            raise ValueError(f"{a}/{b}: FeOs implicitly combines the self edges")
        binary.append(row)
    return json.dumps(list(rows.values()), allow_nan=False), json.dumps(binary, allow_nan=False)
