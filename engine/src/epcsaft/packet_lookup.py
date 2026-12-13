"""Discover parameter packet components from their chemical identifiers."""

from __future__ import annotations

import json
import re
import tomllib as tomllib  # compatibility import
from collections.abc import Callable, Iterator, Mapping, Sequence
from difflib import get_close_matches
from importlib import import_module, resources
from pathlib import Path
from typing import Any, NamedTuple

from .parameters import (
    ParameterError, Parameters, _named, _packet_manifest, _packet_records, _records, _walk_mappings, document_mapping,
)

_ELEMENTS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr "
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og".split()
)
_FORMULA = re.compile(r"((?:[A-Z][a-z]?\d*)+)(?:\^?(\d*[+-])|([+-]\d+))?")

type _SpeciesRows = dict[str, dict[str, Any]]
type _CompoundIdentifiers = tuple[str | None, str | None, str | None, str | None]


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
    """Return the filesystem path to the bundled packet directory."""
    data = resources.files("epcsaft").joinpath("data")
    packets = data.joinpath("packets")
    if isinstance(packets, Path):
        return packets
    # Meson editable installs expose virtual directories but real file paths.
    index = data.joinpath("packet-index.json")
    if isinstance(index, Path):
        return index.parent / "packets"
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
    return (record["source_id"] for record in _walk_mappings(value) if isinstance(record.get("source_id"), str))


def _structure_parser() -> Callable[[str], str | None]:
    try:
        chem = import_module("rdkit.Chem")
        logger = import_module("rdkit.rdBase")
    except ImportError as error:
        raise ImportError("Structure lookup requires RDKit. Install epcsaft[structure].") from error
    options = chem.SmilesParserParams()
    options.parseName = False
    options.allowCXSMILES = False

    def canonical(smiles: str) -> str | None:
        # RDKit accepts names, line terminators and empty molecules in some modes.
        smiles = smiles.strip()
        if not smiles or any(char.isspace() or not char.isprintable() for char in smiles):
            return None
        try:
            with logger.BlockLogs():
                mol = chem.MolFromSmiles(smiles, options)
                if mol is not None:
                    return str(chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))
        except (OverflowError, RuntimeError, ValueError):
            return None
        return None

    return canonical


def _read_packet_index(root: Path) -> dict[str, Any] | None:
    try:
        index: dict[str, Any] = json.loads((root.parent / "packet-index.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        return None
    return index


def _species_rows(index: dict[str, Any] | None) -> tuple[_SpeciesRows, _SpeciesRows]:
    species = index["species"] if index is not None else []
    return (
        {component: row for row in species for component in row["component_ids"]},
        {row["cas"]: row for row in species if row["cas"]},
    )


def _identifiers(
    record: dict[str, Any], by_id: _SpeciesRows, by_cas: _SpeciesRows,
) -> tuple[dict[str, Any], str | None, str | None, _CompoundIdentifiers]:
    identifier = record.get("identifier", {})
    packet_cas = record.get("cas") or identifier.get("cas")
    row = by_id.get(record["component_id"]) or by_cas.get(packet_cas, {})
    packet_formula = record.get("formula") or identifier.get("formula")
    return row, packet_cas, packet_formula, (
        row.get("cas", packet_cas),
        row.get("formula", packet_formula),
        row.get("iupac_name") or identifier.get("iupac_name"),
        identifier.get("smiles"),
    )


def _record_keys(
    record: dict[str, Any],
    row: dict[str, Any],
    packet_cas: str | None,
    packet_formula: str | None,
    identifiers: _CompoundIdentifiers,
) -> tuple[str, tuple[str, ...], str | None, Any, Any, set[str]]:
    component = record["component_id"]
    identifier = record.get("identifier", {})
    _, formula, iupac_name, _ = identifiers
    packet_charge = record.get("fixed", {}).get("charge_number", {}).get("value", {}).get("magnitude")
    charge = row.get("charge")
    name = row.get("name") or record.get("name") or identifier.get("name") or component
    synonyms = tuple(row.get("synonyms", record.get("aliases", ())))
    inchikey = row.get("inchikey")
    labels = (
        component, name, *synonyms, record.get("name"), *record.get("aliases", ()),
        packet_cas, row.get("cas"), identifier.get("name"), identifier.get("iupac_name"),
        identifier.get("inchi"), inchikey, iupac_name, packet_formula, formula,
    )
    formula_charge = charge if row else packet_charge
    keys = {_key(label, formula_charge) for label in labels if label}
    return name, synonyms, inchikey, charge, packet_charge, keys


def _selected_packet_identifiers(
    root: Path, packets: tuple[tuple[str, tuple[str, ...]], ...],
) -> dict[str, _CompoundIdentifiers]:
    """Resolve each selected component from the first matching document in its supplying version."""
    if not root.is_dir():
        return {}
    by_id, by_cas = _species_rows(_read_packet_index(root))
    found: dict[str, _CompoundIdentifiers] = {}
    for packet, components in packets:
        pending = set(components)
        if not pending:
            continue
        name, _, number = packet.partition("/")
        relative = Path(packet)
        if (
            name in {"", ".", ".."}
            or "\0" in name
            or not number.isdecimal()
            or relative.parts != (name, number)
        ):
            continue
        directory = root / relative / "parameters"
        if not directory.is_dir():
            continue
        for path in sorted(directory.glob("*.json")):
            try:
                document = json.loads(path.read_text(encoding="utf-8"))
            except FileNotFoundError:
                continue
            if document.get("schema") != "epcsaft.parameters":
                continue
            for record in document["components"]:
                component = record["component_id"]
                if component not in pending:
                    continue
                row, packet_cas, packet_formula, identifiers = _identifiers(record, by_id, by_cas)
                _, _, _, _, _, keys = _record_keys(record, row, packet_cas, packet_formula, identifiers)
                smiles = identifiers[3]
                smiles_key = smiles.strip() if isinstance(smiles, str) and smiles.strip() else None
                query_key = _key(component)
                if smiles_key == component.strip() or (query_key and query_key in keys):
                    found[component] = identifiers
                    pending.remove(component)
            if not pending:
                break
    return found


def find_packets(query: str, root: str | Path | None = None, *, structure: bool | None = None,
                 packet: str | None = None) -> PacketMatches:
    """Find matching parameter documents and trial their single-component selections.

    Parameters
    ----------
    query : str
        Exact name, synonym, formula, CAS number, InChIKey, InChI string or
        component identifier, or case-sensitive SMILES. Whitespace is ignored
        in other identifiers and trimmed at the ends of SMILES. Formula keys
        retain case and charge. Names and whole InChIKeys are case-insensitive.
    root : str or pathlib.Path, optional
        Packet root. Defaults to the directory returned by installed_packet_root.
    structure : bool, optional
        Interpret the query as SMILES and match canonical isomeric structures.
        Requires the optional RDKit dependency.
    packet : str, optional
        Restrict discovery to this exact packet ID/version.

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
    ImportError
        Structure lookup was requested without RDKit.
    ValueError
        The query is invalid SMILES in structure mode.
    """
    directory = installed_packet_root() if root is None else Path(root).absolute()
    if not directory.is_dir():
        raise FileNotFoundError(f"No packet directory at {directory}. Pass root= with the path to a packet directory.")
    canonical = _structure_parser() if structure else None
    smiles_query = query.strip()
    if canonical is not None:
        parsed = canonical(smiles_query)
        if parsed is None:
            raise ValueError(f"Invalid SMILES: {query!r}")
        smiles_query = parsed
    index = _read_packet_index(directory)
    intended_uses = index["packets"] if index is not None else {}
    by_id, by_cas = _species_rows(index)
    matches = []
    known = set()
    has_extended_catalog = False
    query_key = _key(query)
    versions = (path for path in directory.glob("*/*") if path.is_dir() and path.name.isdecimal())
    for version in sorted(versions, key=lambda path: (path.parent.name, int(path.name))):
        ref = version.relative_to(directory).as_posix()
        if packet is not None and ref != packet:
            continue
        for path in sorted((version / "parameters").glob("*.json")):
            document = json.loads(path.read_text(encoding="utf-8"))
            if document.get("schema") != "epcsaft.parameters":
                continue
            has_extended_catalog |= version.parent.name in {"feos-esper-2023", "feos-rehner-2023"}
            related = _packet_records(document).values()
            for record in document["components"]:
                component = record["component_id"]
                row, packet_cas, packet_formula, identifiers = _identifiers(record, by_id, by_cas)
                cas, formula, iupac_name, smiles = identifiers
                name, synonyms, inchikey, charge, packet_charge, keys = _record_keys(
                    record, row, packet_cas, packet_formula, identifiers,
                )
                known.update(keys)
                smiles_key = None
                if isinstance(smiles, str) and smiles.strip():
                    smiles_key = canonical(smiles) if canonical is not None else smiles.strip()
                if smiles_key != smiles_query and (structure or not query_key or query_key not in keys):
                    continue
                description = (_packet_manifest(version) or {}).get("description")
                records = [record, *(item for group in related for item in group if component in _named(item))]
                source_ids = set(_source_ids(records))
                sources = tuple(
                    (source["citation"], source.get("doi"))
                    for source in document.get("sources", ())
                    if source["source_id"] in source_ids
                )
                refusal = None
                try:
                    Parameters.from_packets(directory, [(ref, [component])])
                except (OSError, KeyError, ValueError) as error:
                    refusal = str(error)
                matches.append(PacketMatch(
                    ref, path.relative_to(directory), component, name, synonyms, cas,
                    inchikey, formula, iupac_name, smiles, charge, packet_charge,
                    intended_uses.get(version.parent.name), description, sources, refusal is None, refusal,
                ))
    if matches:
        version_count = len({row.packet for row in matches})
        message = f"{len(matches)} components in {version_count} packet versions match {query!r}; none is selected."
    else:
        message = f"No packet under {directory} holds a component identified as {query!r}."
        if not structure and (close := get_close_matches(query_key, sorted(known), n=5)):
            message += f" Closest identifiers: {', '.join(close)}."
        if structure:
            message += " Matching uses canonical isomeric SMILES."
        else:
            message += " Matching is exact on identifiers including SMILES; electrolytes are stored as their ions."
        if has_extended_catalog:
            message += " Species found only in the Esper or Rehner packets are searchable by name, CAS number or InChI string."
    if index is None:
        message += " The packet index is absent; only packet-carried identifiers were searched."
    return PacketMatches(matches, message)


def _named_parameters(
    names: Sequence[str], packet: str | Sequence[str], root: str | Path | None,
    k_ij: Mapping[tuple[str, str], float] | None, l_ij: Mapping[tuple[str, str], float] | None,
) -> tuple[Parameters, tuple[dict[str, Any], ...]]:
    directory = installed_packet_root() if root is None else Path(root).absolute()
    if isinstance(names, str) or len(names) == 0:
        raise ParameterError("supply a sequence of component names")
    versions = [packet] * len(names) if isinstance(packet, str) else packet
    if not isinstance(versions, Sequence) or len(versions) != len(names):
        raise ParameterError("supply one packet/version per component")
    selection: dict[str, list[str]] = {}
    for name, version in zip(names, versions, strict=True):
        if not isinstance(version, str) or not re.fullmatch(r"[^/]+/[0-9]+", version):
            raise ParameterError(f"expected an explicit packet/version, got {version!r}")
        matches = find_packets(name, directory, packet=version)
        if not matches:
            raise ParameterError(f"{version} has no exact match for {name!r}")
        if len(matches) != 1:
            raise ParameterError(f"ambiguous {name!r} in {version}: {[row.component_id for row in matches]}")
        match = matches[0]
        if match.document.name != "parameters.json":
            raise ParameterError(f"{match.document} is not the packet's parameters.json")
        if version in selection and version != next(reversed(selection)):
            raise ParameterError("keep components from each packet together to preserve pair declarations and order")
        selection.setdefault(version, []).append(match.component_id)

    parameters = Parameters.from_packets(directory, list(selection.items()), k_ij=k_ij, l_ij=l_ij)
    records = _records(document_mapping(parameters)["materialization"], "materialization")
    fingerprints = _packet_fingerprints(directory, selection)
    return parameters, tuple({**row, "packet_fingerprint": fingerprints.get(row.get("packet", ""))} for row in records)


def _packet_fingerprints(directory: Path, selection: Mapping[str, list[str]]) -> dict[str, str]:
    try:
        locks = json.loads((directory.parent / "packet-locks.json").read_text(encoding="utf-8"))["packets"]
    except FileNotFoundError:
        return {}
    fingerprints = {}
    for lock in locks:
        ref = f"{lock['packet_id']}/{lock['packet_version']}"
        if ref in selection:
            if ref in fingerprints:
                raise ParameterError(f"duplicate packet lock for {ref}")
            fingerprints[ref] = lock["packet_fingerprint"]
    return fingerprints
