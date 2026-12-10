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
    ExchangeResult, Record, RejectedRow, account, coefficient, document, exchange_parameters, number, pair,
    pair_values, positive_association, provenance, require_keys, scalar,
)


class _DuplicateObject(dict[str, object]):
    def __init__(self, items: list[tuple[str, object]]) -> None:
        super().__init__(items)
        self.pairs = tuple(items)


def _items(record: Record) -> tuple[tuple[str, object], ...]:
    return record.pairs if isinstance(record, _DuplicateObject) else tuple(record.items())


def _has_duplicate_member(value: object) -> bool:
    if isinstance(value, _DuplicateObject):
        return True
    if isinstance(value, dict):
        return any(_has_duplicate_member(item) for item in value.values())
    if isinstance(value, list):
        return any(_has_duplicate_member(item) for item in value)
    return False


def _records(payload: str) -> list[object]:
    def object_pairs(items: list[tuple[str, object]]) -> Record:
        if len({key for key, _ in items}) != len(items):
            return _DuplicateObject(items)
        return dict(items)

    data = json.loads(payload, parse_float=Decimal, parse_int=Decimal, object_pairs_hook=object_pairs)
    if not isinstance(data, list):
        raise ValueError("expected a FeOs JSON record array")
    return data


def _row(value: object) -> Record:
    if not isinstance(value, dict):
        raise ValueError("expected a FeOs record object")
    if _has_duplicate_member(value):
        raise ValueError("duplicate FeOs JSON member")
    return value


def _names(identifier: object) -> tuple[str, ...]:
    if not isinstance(identifier, dict):
        return ()
    return tuple(dict.fromkeys(
        value for key, value in _items(identifier) if key == "name" and isinstance(value, str) and value
    ))


def import_feos(pure_json: str, binary_json: str = "[]", *, source: str = "FeOs PC-SAFT") -> ExchangeResult:
    """Return admitted records and refusals using zero k_ij for undeclared pairs."""
    records = _records(pure_json)
    if not records:
        raise ValueError("empty FeOs pure record array")
    rejected: list[RejectedRow] = []
    choice = {"mu": ("dipole-dipole", "dipole", "debye"),
              "q": ("quadrupole-quadrupole", "quadrupole", "debye * angstrom")}
    admitted: list[tuple[str, str | None, Record, list[Record], list[Record], float]] = []
    names: set[str] = set()

    def add_moment(component: Record, field: str, moment: float, locator: str) -> None:
        _, stem, unit = choice[field]
        for family, value, units in ((f"{stem}_moment", moment, unit),
                                     (f"{stem}_count", float(moment > 0), "dimensionless")):
            component["coefficients"].append(coefficient(f"component/{component['component_id']}", family,
                                                         value, units, provenance(source, f"{locator}.{field}")))

    for index, raw in enumerate(records):
        locator = f"pure[{index}]"
        labels = tuple(dict.fromkeys(
            name for key, value in _items(raw) if key == "identifier" for name in _names(value)
        )) if isinstance(raw, dict) else ()
        with account(rejected, locator, (labels,)):
            record = _row(raw)
            if not labels or labels[0] in names:
                raise ValueError("invalid or duplicate component name")
            identifier = record["identifier"]
            for key, label in identifier.items():
                if label is not None and not isinstance(label, str):
                    raise ValueError(f"invalid identifier {key}")
            if "mu" in record and "q" in record:
                raise ValueError("combined dipole/quadrupole FeOs law is unsupported")
            if not isinstance(record.get("association_sites", []), list):
                raise ValueError("expected a FeOs association_sites array")
            field = next((field for field in choice if field in record), None)
            moment = number(record[field], field) if field is not None else 0.0
            if field is not None and moment < 0:
                raise ValueError(f"negative {choice[field][1]} moment")
            try:
                component, component_sites, own, size = pure(
                    {k: v for k, v in record.items() if k not in choice}, locator, source, False,
                )
            except (Refused, KeyError, TypeError, ArithmeticError, AttributeError) as error:
                raise ValueError(str(error)) from error
            if field is not None:
                add_moment(component, field, moment, locator)
            document(source, [component], [], component_sites, own, polar=choice[field][0] if field else "none")
            names.add(labels[0])
            admitted.append((locator, field, component, component_sites, own, size))

    polar_fields = {field for _, field, *_ in admitted if field is not None}
    polar = next(iter(polar_fields)) if len(polar_fields) == 1 else None
    components: list[Record] = []
    sites: list[Record] = []
    edges: list[Record] = []
    self_edges: set[str] = set()
    sizes: dict[str, float] = {}
    identifiers: dict[str, Record] = {}
    identities: dict[tuple[str, str], set[str]] = {}
    for locator, field, component, component_sites, own, size in admitted:
        cid = component["component_id"]
        if field is not None and polar is None:
            rejected.append(RejectedRow(locator, ((cid,),), "combined dipole/quadrupole FeOs law is unsupported"))
            continue
        if field is None and polar is not None:
            add_moment(component, polar, 0.0, locator)
        components.append(component)
        sites.extend(component_sites)
        edges.extend(own)
        if own:
            self_edges.add(cid)
        sizes[cid] = size
        identifiers[cid] = component["identifier"]
        for key, label in identifiers[cid].items():
            if label:
                identities.setdefault((key, label), set()).add(cid)

    def candidate_sets(identifier: Record) -> list[set[str]]:
        return [identities[(key, label)] for key, label in _items(identifier)
                if isinstance(label, str) and label and (key, label) in identities]

    def resolve(identifier: Record) -> str:
        sets = candidate_sets(identifier)
        common = set.intersection(*sets) if sets else set()
        if len(common) != 1:
            raise ValueError(f"unknown or ambiguous FeOs binary endpoint {identifier!r}")
        cid, = common
        retained = identifiers[cid]
        if any(key in retained and retained[key] != label for key, label in identifier.items() if label):
            raise ValueError(f"conflicting FeOs binary endpoint {identifier!r}")
        return cid

    def endpoints(identifier: object) -> tuple[str, ...]:
        if not isinstance(identifier, dict):
            return ()
        sets = candidate_sets(identifier)
        common = set.intersection(*sets) if sets else set()
        found = common if (len(common) == 1 and not isinstance(identifier, _DuplicateObject)) else set().union(*sets)
        return tuple(dict.fromkeys((*_names(identifier), *sorted(found))))

    binaries: dict[frozenset[str], tuple[float, list[Record] | None, Record]] = {}
    site_labels = {(site["component_id"], site["site_id"]) for site in sites}
    for index, raw in enumerate(_records(binary_json)):
        locator = f"binary[{index}]"
        ends = tuple(
            tuple(dict.fromkeys(name for key, value in _items(raw) if key == slot for name in endpoints(value)))
            for slot in ("id1", "id2")
        ) if isinstance(raw, dict) else ()
        with account(rejected, locator, ends, distinct=True):
            row = _row(raw)
            require_keys(row, "id1 id2 k_ij association_sites", "FeOs binary record")
            a, b = (resolve(_row(row.get(key))) for key in ("id1", "id2"))
            key = frozenset((a, b))
            if a == b or key in binaries:
                raise ValueError("duplicate or self binary pair")
            k = number(row.get("k_ij", 0), "k_ij")
            prov = provenance(source, locator)
            explicit: list[Record] | None = None
            if "association_sites" in row:
                cross = row["association_sites"]
                donors = [(i, j) for i, j in ((a, b), (b, a))
                          if (i, "a") in site_labels and (j, "b") in site_labels]
                if not isinstance(cross, list) or len(cross) != 1 or not donors:
                    raise ValueError("unsupported cross-association site record")
                record = _row(cross[0])
                if set(record) != {"kappa_ab", "epsilon_k_ab"}:
                    raise ValueError("unsupported cross-association site record")
                energy = number(record["epsilon_k_ab"], "epsilon_k_ab")
                volume = number(record["kappa_ab"], "kappa_ab")
                converted = geometric_to_arithmetic_volume(volume, sizes[a], sizes[b])
                positive_association(energy, converted)
                explicit = [edge(i, j, energy, converted, prov) for i, j in donors]
            binaries[key] = k, explicit, prov

    refusals = [row for row in rejected if len(row.endpoints) == 2]
    unresolved: set[frozenset[str]] = set()
    pairs: list[Record] = []
    for a, b in combinations(sizes, 2):
        key = frozenset((a, b))
        if key not in binaries and any(row.applies_to({a}, {b}) for row in refusals):
            unresolved.add(key)
            continue
        k, explicit, prov = binaries.get(key, (0.0, None, provenance(source, "FeOs default k_ij=0")))
        pairs.append(pair(a, b, k, 0.0, prov))
        if explicit is not None:
            edges.extend(sorted(explicit, key=lambda item: item["endpoint_a"]["component_id"] != a))
        elif {a, b} <= self_edges:
            edges.extend(rule(i, j, prov) for i, j in ((a, b), (b, a)))
    params = (document(source, components, pairs, sites, edges, polar=choice[polar][0] if polar else "none",
                       unresolved=unresolved) if components else None)
    return ExchangeResult(params, tuple(rejected))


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
            energy = scalar(item["energy_over_k"], "kelvin")
            volume = scalar(item["volume"], "dimensionless")
            positive_association(energy, volume)
            active[key] = energy, volume
        elif (kind == "combining-rule" and key[0] != key[1] and
              "volume_correction" not in item and "energy_correction" not in item and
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
