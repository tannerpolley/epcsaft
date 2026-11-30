"""Discover parameter packet components from their chemical identifiers."""

from __future__ import annotations

import json
import re
import tomllib
from collections.abc import Iterator
from difflib import get_close_matches
from pathlib import Path
from typing import Any, NamedTuple

from .parameters import Parameters, _named

_ELEMENTS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr "
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
)
_FORMULA = re.compile(r"((?:[A-Z][a-z]?\d*)+)(?:\^?(\d*[+-])|([+-]\d+))?")


class PacketMatch(NamedTuple):
    """A component match in a parameter document.

    Attributes
    ----------
    packet : str
        Packet identifier and version, separated by a slash.
    document : pathlib.Path
        Parameter document path relative to the searched root.
    component_id : str
        Component identifier for explicit selection.
    name : str
        Common name, with the component ID as a fallback.
    cas, inchikey, formula, iupac_name, smiles : str or None
        Chemical identifiers. The curated formula is in Hill order without
        charge. SMILES comes from the packet record when available.
    synonyms : tuple of str
        Curated synonyms or packet aliases when no species row joins.
    charge, packet_charge : float or None
        Curated species charge and the packet's declared charge, respectively,
        in elementary-charge units. Each is None if unavailable from its source.
    intended_use, description : str or None
        Packet's intended use and the version description.
    sources : tuple of tuple
        Citation and DOI pairs from component, correlation, pair and association
        topology records naming the component. Missing DOIs are None.
    loadable : bool
        Whether Parameters.from_packets admits this single-component selection.
    load_refusal : str or None
        The loader's refusal message, when it refuses the selection.
    """

    packet: str
    document: Path
    component_id: str
    name: str
    synonyms: tuple[str, ...]
    cas: str | None
    inchikey: str | None
    formula: str | None
    iupac_name: str | None
    smiles: str | None
    charge: float | None
    packet_charge: float | None
    intended_use: str | None
    description: str | None
    sources: tuple[tuple[str, str | None], ...]
    loadable: bool
    load_refusal: str | None


class PacketMatches(tuple[PacketMatch, ...]):
    """Ordered tuple of packet matches with a discovery message."""

    def __new__(cls, rows: list[PacketMatch], message: str) -> PacketMatches:
        result = super().__new__(cls, rows)
        result.message = message
        return result

    message: str


def installed_packet_root() -> Path:
    """Return the package's packet directory, which may be absent on source installs."""
    return Path(__file__).resolve().parent / "data" / "packets"


def _key(label: str, charge: float | None = None) -> str:
    label = "".join(label.split())
    match = _FORMULA.fullmatch(label)
    if not match or any(symbol not in _ELEMENTS for symbol in re.findall(r"[A-Z][a-z]?", label)):
        return label.casefold()
    formula, suffix, sign_first = match.groups()
    if sign_first:
        suffix = sign_first[1:] + sign_first[0]
    if suffix is None and charge:
        count = f"{abs(charge):g}" if abs(charge) != 1 else ""
        suffix = count + ("+" if charge > 0 else "-")
    return formula + (suffix or "")


def _source_ids(value: Any) -> Iterator[str]:
    if isinstance(value, dict):
        if isinstance(source_id := value.get("source_id"), str):
            yield source_id
        for child in value.values():
            yield from _source_ids(child)
    elif isinstance(value, list):
        for child in value:
            yield from _source_ids(child)


def find_packets(query: str, root: str | Path | None = None) -> PacketMatches:
    """Find matching parameter documents and trial their single-component selections.

    Parameters
    ----------
    query : str
        Exact name, synonym, formula, CAS number, InChIKey, InChI string or
        component identifier. Whitespace is ignored. Formula keys retain case
        and charge. Names and whole InChIKeys are case-insensitive.
    root : str or pathlib.Path, optional
        Packet root. Defaults to the directory returned by installed_packet_root.

    Returns
    -------
    matches : PacketMatches
        Rows in packet ID, numeric version and document order, with a message
        describing the result. Consult the packet's intended use and sources
        before selecting parameters.

    Raises
    ------
    FileNotFoundError
        The packet root does not exist or is not a directory.
    """
    directory = installed_packet_root() if root is None else Path(root)
    if not directory.is_dir():
        raise FileNotFoundError(f"No packet directory at {directory}. Pass root= with the path to a packet directory.")
    try:
        index = json.loads((directory.parent / "packet-index.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        index = None
    species = index["species"] if index is not None else []
    intended_uses = index["packets"] if index is not None else {}
    by_id = {component: row for row in species for component in row["component_ids"]}
    by_cas = {row["cas"]: row for row in species if row["cas"]}
    matches = []
    known = set()
    has_extended_catalog = False
    query_key = _key(query)
    versions = (path for path in directory.glob("*/*") if path.is_dir() and path.name.isdecimal())
    for version in sorted(versions, key=lambda path: (path.parent.name, int(path.name))):
        packet = version.relative_to(directory).as_posix()
        for path in sorted((version / "parameters").glob("*.json")):
            document = json.loads(path.read_text(encoding="utf-8"))
            if document.get("schema") != "epcsaft.parameters":
                continue
            has_extended_catalog |= version.parent.name in {"feos-esper-2023", "feos-rehner-2023"}
            topology = document.get("topology", {})
            related = (document.get("correlations", ()), document.get("pairs", ()),
                       *(topology.get(key, ()) for key in ("sites", "edges", "no_cross_association")))
            for record in document["components"]:
                component = record["component_id"]
                identifier = record.get("identifier", {})
                cas = record.get("cas") or identifier.get("cas")
                row = by_id.get(component) or by_cas.get(cas, {})
                packet_charge = record.get("fixed", {}).get("charge_number", {}).get("value", {}).get("magnitude")
                charge = row.get("charge")
                name = row.get("name") or record.get("name") or identifier.get("name") or component
                synonyms = tuple(row.get("synonyms", record.get("aliases", ())))
                packet_formula = record.get("formula") or identifier.get("formula")
                formula = row.get("formula", packet_formula)
                iupac_name = row.get("iupac_name") or identifier.get("iupac_name")
                inchikey = row.get("inchikey")
                labels = (
                    component, name, *synonyms, record.get("name"), *record.get("aliases", ()),
                    cas, row.get("cas"), identifier.get("name"), identifier.get("iupac_name"),
                    identifier.get("inchi"), inchikey, iupac_name, packet_formula, formula,
                )
                formula_charge = charge if row else packet_charge
                keys = {_key(label, formula_charge) for label in labels if label}
                known.update(keys)
                if not query_key or query_key not in keys:
                    continue
                manifest = version / "packet.toml"
                description = tomllib.loads(manifest.read_text(encoding="utf-8")).get("description") if manifest.is_file() else None
                records = [record, *(item for group in related for item in group if component in _named(item))]
                source_ids = set(_source_ids(records))
                sources = tuple(
                    (source["citation"], source.get("doi"))
                    for source in document.get("sources", ())
                    if source["source_id"] in source_ids
                )
                refusal = None
                try:
                    Parameters.from_packets(directory, [(packet, [component])])
                except (OSError, KeyError, ValueError) as error:
                    refusal = str(error)
                matches.append(PacketMatch(
                    packet, path.relative_to(directory), component, name, synonyms, row.get("cas", cas),
                    inchikey, formula, iupac_name, identifier.get("smiles"), charge, packet_charge,
                    intended_uses.get(version.parent.name), description, sources, refusal is None, refusal,
                ))
    if matches:
        version_count = len({row.packet for row in matches})
        message = f"{len(matches)} components in {version_count} packet versions match {query!r}; none is selected."
    else:
        message = f"No packet under {directory} holds a component identified as {query!r}."
        if close := get_close_matches(query_key, sorted(known), n=5):
            message += f" Closest identifiers: {', '.join(close)}."
        message += " Matching is exact on name, synonym, formula, CAS number or InChIKey; electrolytes are stored as their ions."
        if has_extended_catalog:
            message += " Species found only in the Esper or Rehner packets are searchable by name, CAS number or InChI string."
    if index is None:
        message += " The packet index is absent; only packet-carried identifiers were searched."
    return PacketMatches(matches, message)
