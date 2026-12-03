"""Read named, unit-bearing physical parameter declarations.

``parameter_document`` selects and combines retained packet records;
``Parameters.from_mapping`` maps declared names and units into the native
parameter owner (ALG-PARAMETERS). Source values, model choices and units
remain explicit. Selecting components does not fit or validate parameters.
"""

from __future__ import annotations

import json
import tomllib
import warnings
from collections.abc import Iterator, Mapping, Sequence
from copy import deepcopy
from pathlib import Path
from typing import Any, cast

from . import _core

ParameterError = _core.ParameterError
OutsideDomain = _core.OutsideDomain


class DomainWarning(UserWarning):
    """A returned calculation exceeds one or more declared parameter domain bounds."""


def _warn_domains(violations: list[OutsideDomain]) -> None:
    message = "; ".join(f"{r.packet}/{r.domain_id}: {r.variable}={r.value:g} {r.side} {r.bound:g} {r.unit}"
                        for r in violations)
    warnings.warn(message, DomainWarning, skip_file_prefixes=(str(Path(__file__).parent),))


# Top-level keys: those read below, record metadata, and records the caller reads (reaction sets come from the caller).
_KEYS = {*"schema schema_version components correlations pairs model_families model_coefficients topology".split(),
         *"document_id document_version purpose sources domains materialization".split(),
         *"reaction_correlations empirical_density_correction cation_mixing pathway_weight".split()}


def _mapping(value: object, name: str) -> Mapping[str, object]:
    if not isinstance(value, Mapping):
        raise _core.ParameterError(f"{name} must be a mapping")
    return value


def _array(value: object, name: str) -> Sequence[object]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)):
        raise _core.ParameterError(f"{name} must be an array")
    return value


def _has_born_solvent_declaration(records: Iterator[Mapping[str, object]]) -> bool:
    return any(isinstance(fixed := record.get("fixed"), Mapping) and "born_solvent" in fixed for record in records)


def _sources(value: object) -> Iterator[dict[str, Any]]:
    """Every provenance entry at any depth that cites a domain."""
    if isinstance(value, Mapping):
        provenance = value.get("provenance")
        for source in provenance if isinstance(provenance, (list, tuple)) else (provenance,):
            if isinstance(source, Mapping) and isinstance(source.get("domain_id"), str):
                yield cast(dict[str, Any], source)
        for child in value.values():
            yield from _sources(child)
    elif isinstance(value, (list, tuple)):
        for child in value:
            yield from _sources(child)


def _own(*records: object, value: object = None) -> list[object]:
    """Each record's own provenance, plus the consumed scalar value (walked recursively for nested evidence)."""
    return [*({"provenance": r["provenance"]} for r in records if isinstance(r, Mapping) and "provenance" in r), value]


def _unstamped(value: object) -> object:
    """A declaration without the supplying packets ``parameter_document`` records in its citations."""
    if isinstance(value, Mapping):
        return {key: _unstamped(child) for key, child in value.items() if key != "packet"}
    return [_unstamped(child) for child in value] if isinstance(value, (list, tuple)) else value


class _Entries(list[_core.ParameterEntry]):
    """Keep each parsed scalar beside its source value for inverse mapping, and the domains its declaration cites."""

    def __init__(self) -> None:
        super().__init__()
        self.values: list[list[Any]] = []
        self.scalars: list[tuple[int, Any, str]] = []
        self.cited: set[tuple[str | None, str]] = set()  # (supplying packet, domain_id)

    def cite(self, declared: object) -> None:
        self.cited |= {(source.get("packet"), source["domain_id"]) for source in _sources(declared)}

    def add(self, identity: object, field: str, index: Sequence[int], value: object, name: str, declared: object, *,
            repeat_of: str | None = None) -> None:
        """Append one scalar; ``declared`` is what the document declares it with, None for a value the reader supplies."""
        self.cite(declared)
        if repeat_of is not None:
            slot = next(i for i, entry in enumerate(self) if entry.identity == repeat_of and entry.field == field)
            self.values[slot].append(value)
        else:
            if not isinstance(identity, str):
                raise _core.ParameterError(f"{name} has no parameter identity")
            item = _mapping(value, f"{name}.value")
            magnitude, unit = item.get("magnitude"), item.get("unit")
            if not isinstance(unit, str) or magnitude is None:
                raise _core.ParameterError(f"{name}.value must contain magnitude and unit")
            entry = _core.ParameterEntry()
            entry.identity, entry.field, entry.index, entry.magnitude, entry.unit = identity, field, list(index), cast(float, magnitude), unit
            self.append(entry)
            self.values.append([value])


def _scalar(item: Mapping[str, object], field: str, index: Sequence[int], laws: dict[str, tuple[int, Mapping[str, object]]],
            entries: _Entries) -> None:
    """One scalar record: exactly one of value or temperature_law; laws and volume corrections are numbered by identity."""
    identity = item.get("identity")
    if not isinstance(identity, str):
        raise _core.ParameterError(f"{field} record has no identity")
    if ("value" in item) == ("temperature_law" in item):
        raise _core.ParameterError(f"{identity} needs exactly one of value or temperature_law")
    if "value" in item and field != "association_volume_correction":
        entries.add(identity, field, index, item["value"], identity, _own(item, value=item["value"]))
        return
    number, first = laws.setdefault(identity, (len(laws), item))
    if first is not item and _unstamped(first) != _unstamped(item):
        raise _core.ParameterError(f"conflicting declarations of {identity}")
    if "value" in item:
        entries.add(identity, field, (number, *index), item["value"], identity, _own(item, value=item["value"]))
        return
    law = _mapping(item["temperature_law"], f"{identity}.temperature_law")
    if law.get("form") != "polynomial-plus-reciprocal-temperature":
        raise _core.ParameterError(f"unknown temperature law form {law.get('form')} for {identity}")
    entries.add(identity, f"{field}_temperature_law", (number, *index), law.get("reference_temperature"), identity,
                _own(item, law, value=law.get("reference_temperature")))
    for term_value in _array(law.get("terms", ()), f"{identity} terms"):
        term = _mapping(term_value, f"{identity} term")
        power, coefficient = term.get("power"), _mapping(term.get("coefficient"), f"{identity} coefficient")
        if not isinstance(power, int) or isinstance(power, bool) or power < 0:
            raise _core.ParameterError(f"invalid temperature law power {power} for {identity}")
        entries.add(coefficient.get("identity"), "temperature_law_coefficient", (number, power), coefficient.get("value"), identity,
                    _own(term, coefficient, value=coefficient.get("value")), repeat_of=cast(str, coefficient.get("identity")) if first is not item else None)
    if "reciprocal_temperature_slope" in law:
        slope = _mapping(law["reciprocal_temperature_slope"], f"{identity} reciprocal slope")
        entries.add(slope.get("identity"), "temperature_law_reciprocal_slope", (number,), slope.get("value"), identity,
                    _own(slope, value=slope.get("value")), repeat_of=cast(str, slope.get("identity")) if first is not item else None)


def _choice(families: Sequence[object], kind: str, entries: _Entries, default: str | None = None) -> str:
    """The declared choice of one family kind; build_parameters owns the admissible choices."""
    records = [record for record in (_mapping(item, "model_families") for item in families) if record.get("kind") == kind]
    if len(records) > 1:
        raise _core.ParameterError(f"duplicate model choice {kind}")
    entries.cite(_own(*records))
    found = records[0].get("choice") if records else default
    if not isinstance(found, str):
        raise _core.ParameterError(f"unknown {kind} model choice {found}")
    return found


def _family_key(record: Mapping[str, Any]) -> dict[str, Any]:
    """Consumed fields of a model_families record, without supplier stamps."""
    kind, choice = record.get("kind"), record.get("choice")
    fields: tuple[str, ...] = ("choice",)
    if kind == "electrolyte":
        fields = ("choice", "ionic_dispersion", *(("c_shell", "c_dielectric") if choice in ("born", "msa-born") else ()))
    elif kind == "permittivity" and choice == "solvent-volume-weighting":
        fields = ("choice", "normalization", "reference_temperature", "reference_pressure")
    elif kind == "permittivity" and choice == "solvent-mole-weighting":
        fields = ("choice", "solvents", "normalization")
    key = {k: sorted(record[k]) if k == "solvents" else _unstamped(record[k]) for k in fields if k in record}
    if kind == "permittivity" and choice == "solvent-volume-weighting":
        key.setdefault("normalization", "solvent-normalized")
    return key


def _named(record: Mapping[str, Any]) -> set[str]:
    """The component ids one component, pair, correlation, site, edge or no-cross record names."""
    ends = [record[key] for key in ("endpoint_a", "endpoint_b") if key in record]
    return {item[key] for item in (record, *ends) for key in ("component_id", "component_id_a", "component_id_b") if key in item}


def _cation_mixing(document: Mapping[str, Any], selected: Sequence[str]) -> list[dict[str, Any]]:
    value = document.get("cation_mixing", [])
    records = [_cation_mixing_record(v, document) for v in ([value] if isinstance(value, Mapping) else _array(value, "cation_mixing"))]
    admitted = sorted(records, key=lambda r: r["cations"])
    if len({tuple(r["cations"]) for r in admitted}) != len(admitted):
        raise ParameterError("duplicate cation_mixing pair")
    chosen = [r for r in admitted if set(r["cations"]) <= set(selected)]
    if any(not {r["solvent"], *r["cations"], r["anion"]} <= set(selected) for r in chosen):
        raise ParameterError("cation_mixing selection omits its solvent or anion")
    return chosen


def _cation_mixing_record(value: object, document: Mapping[str, Any]) -> dict[str, Any]:
    record = dict(_mapping(value, "cation_mixing"))
    names = [record.get("solvent"), *_array(record.get("cations"), "cations"), record.get("anion")]
    available = {c["component_id"] for c in document["components"]}
    if set(record) != {"solvent", "cations", "anion", "coefficients"}:
        raise ParameterError(f"cation_mixing keys {sorted(record)}; expected anion, cations, coefficients, solvent")
    if len(names) != 4:
        raise ParameterError(f"cation_mixing names {len(names)} participants; expected a solvent, two cations and an anion")
    if len(_array(record.get("coefficients"), "cation_mixing coefficients")) != 2:
        raise ParameterError("cation_mixing requires two coefficients")
    if unknown := [n for n in names if not isinstance(n, str) or n not in available]:
        raise ParameterError(f"cation_mixing participants are not known components: {unknown}")
    if len(set(names)) != 4:
        raise ParameterError(f"cation_mixing participants are not distinct: {names}")
    record["cations"] = sorted(cast(list[str], names[1:3]))
    return record


def _manifest_domains(manifest: Sequence[Mapping[str, Any]], declared: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Manifest domains with the temperature and pressure limits only parameters.json states, each in its own unit."""
    limits = {d["domain_id"]: {
        key: d[key] if isinstance(d[key], Mapping) else {"magnitude": d[key], "unit": d.get(f"{field}_unit", "")}
        for field in ("temperature", "pressure") for key in (f"{field}_min", f"{field}_max") if key in d
    } for d in declared if d.get("kind") != "unknown"}
    domains = [{**limits.pop(d["domain_id"], {}), **d} for d in manifest]
    return domains + [{"domain_id": domain_id, **found} for domain_id, found in limits.items() if found]


def parameter_document(root: str | Path, packets: Sequence[tuple[str, Sequence[str]]], *,
                       k_ij: Mapping[tuple[str, str], float] | None = None,
                       l_ij: Mapping[tuple[str, str], float] | None = None) -> dict[str, object]:
    """Combine selected packet components into one parameter document.

    Parameters
    ----------
    root : str or pathlib.Path
        Packet root containing ``<packet>/parameters/parameters.json``.
    packets : sequence of tuple
        (Packet identifier/version, component identifiers) in output order.
    k_ij : mapping of tuple of str to float, optional
        Dimensionless unlike dispersion-energy corrections. Each supplied
        value replaces that pair's constant and temperature-law declarations.
    l_ij : mapping of tuple of str to float, optional
        Dimensionless unlike diameter corrections, replacing existing values.

    Returns
    -------
    document : dict
        Version-1 ``epcsaft.parameters`` declaration with retained source/domain
        materialization records. Unit-bearing scalar values keep their units.
        Each provenance entry that cites a domain gains its supplying ``packet``.

    Raises
    ------
    ParameterError
        A packet form is unsupported, a selected component is absent, model
        choices/coefficients conflict, cation mixing is incompletely selected,
        or an override does not name two distinct selected components.
    OSError
        A packet file cannot be read.
    json.JSONDecodeError
        A packet contains invalid JSON; missing required keys raise ``KeyError``.

    Notes
    -----
    Only records wholly within each packet's component selection are retained.
    A component with no association sites can join the general-site model;
    other conflicting model choices are refused. Duplicate components are
    refused later by ``Parameters.from_mapping``, not by this merge function.
    """
    merged: dict[str, Any] = {"schema": "epcsaft.parameters", "schema_version": 1, "components": [], "correlations": [],
                              "pairs": [], "model_coefficients": None, "materialization": [],
                              "topology": {"sites": [], "edges": [], "no_cross_association": []}}
    families: dict[str, tuple[str, Mapping[str, Any]]] = {}
    absent = {kind: {"kind": kind, "choice": "none"} for kind in ("base", "association", "electrolyte", "permittivity", "polar")}
    documents: list[tuple[str, object, set[str]]] = []
    selected: set[str] = set()
    for packet, names in packets:
        path = Path(root) / packet / "parameters" / "parameters.json"
        document = json.loads(path.read_text(encoding="utf-8"))
        if document.get("schema") != "epcsaft.parameters" or document.get("schema_version") != 1 or set(document) - _KEYS:
            raise _core.ParameterError(f"{packet} is not a schema 1 parameter document the Engine reads")
        mixing = _cation_mixing(document, [name for _, ids in packets for name in ids])
        for record in mixing:
            if not {record["solvent"], *record["cations"], record["anion"]} <= set(names):
                raise ParameterError("cation_mixing must come from one complete source selection")
            records = merged.setdefault("cation_mixing", [])
            same = next((r for r in records if r["cations"] == record["cations"]), None)
            if same is not None and same != record:
                raise ParameterError("conflicting cation_mixing declarations")
            if same is None:
                records.append(record)
        chosen = set(names)
        if missing := sorted(chosen - {c["component_id"] for c in document["components"]}):
            raise _core.ParameterError(
                f"{packet} has no component {missing[0]}; see components[].component_id in {path}"
            )
        selected |= chosen  # a component taken twice is refused by from_mapping as a duplicate component_id
        declared = {record["kind"]: record for record in document.get("model_families", ())}
        for kind in absent:
            record = declared.get(kind, absent[kind])
            first, kept = families.setdefault(kind, (packet, record))
            this, that = _family_key(record), _family_key(kept)
            if this == that and kept is absent[kind]:
                families[kind] = (packet, record)  # an omitted family never displaces a declared one
            if this == that or (kind == "association" and record["choice"] == "none"):
                continue
            # A component without sites joins general-site exactly; every other difference is refused.
            if kind != "association" or kept["choice"] != "none":
                raise _core.ParameterError(f"{kind} model {this} in {packet} conflicts with {that} in {first}")
            families[kind] = (packet, record)
        coefficients = document.get("model_coefficients", [])
        if merged["model_coefficients"] is not None and _unstamped(merged["model_coefficients"]) != _unstamped(coefficients):
            raise _core.ParameterError(f"model_coefficients of {packet} differ from those of {packets[0][0]}")
        if merged["model_coefficients"] is None:
            merged["model_coefficients"] = coefficients
        retained = [c for name in names for c in document["components"] if c["component_id"] == name]
        if retained and _has_born_solvent_declaration(iter(document["components"])) and not _has_born_solvent_declaration(iter(retained)):
            retained[0].setdefault("fixed", {})["born_solvent"] = {"value": {"magnitude": 0, "unit": "dimensionless"}}
        merged["components"] += retained
        topology = document.get("topology", {})
        for into, key, items in [(merged, "correlations", document), (merged, "pairs", document)] + [
                (merged["topology"], key, topology) for key in ("sites", "edges", "no_cross_association")]:
            into[key] += [r for r in items.get(key, ()) if _named(r) <= chosen]
        manifest = Path(root) / packet / "packet.toml"
        manifest_domains = tomllib.loads(manifest.read_text(encoding="utf-8"))["domains"] if manifest.is_file() else ()
        domains = _manifest_domains(manifest_domains, document.get("domains", []))
        own_ids = {d["domain_id"] for d in (*domains, *document.get("domains", ()))}
        cited = {source["domain_id"] for source in _sources(document)} if domains else set()
        documents.append((packet, document, own_ids))
        merged["materialization"].append({"packet": packet, "components": list(names),
                                          "sources": document.get("sources", []), "domains": domains,
                                          "document_wide_domains": [d["domain_id"] for d in domains if d["domain_id"] not in cited]})
        for entry in document.get("materialization", ()):
            if inherited := [d for d in _manifest_domains((), entry.get("domains", ())) if d["domain_id"] not in own_ids]:
                merged["materialization"].append({
                    **entry, "components": [c for c in entry.get("components", ()) if c in chosen], "domains": inherited})
    merged["model_families"] = [record for kind, (_, record) in families.items() if record is not absent[kind]]
    # After the merge, so packets that repeat a declaration still compare equal; local domains supersede inherited stamps.
    for packet, document, own_ids in documents:
        for source in _sources(document):
            if source["domain_id"] in own_ids or "packet" not in source:
                source["packet"] = packet
    for family, values in (("k_ij", k_ij or {}), ("l_ij", l_ij or {})):
        for (a, b), magnitude in values.items():
            if a == b or not {a, b} <= selected:
                raise _core.ParameterError(f"{family} pair ({a}, {b}) needs two selected components")
            pair = next((p for p in merged["pairs"] if {p["component_id_a"], p["component_id_b"]} == {a, b}), None)
            if pair is None:
                pair = {"component_id_a": a, "component_id_b": b, "coefficients": []}
                merged["pairs"].append(pair)
            # A set k_ij also replaces the pair's k_ij temperature law and reciprocal-temperature slope.
            old = [c for c in pair["coefficients"] if c["family"].startswith(family)]
            pair["coefficients"] = [c for c in pair["coefficients"] if c not in old] + [{
                "identity": next((c["identity"] for c in old if c["family"] == family), f"pair/{a}/{b}/{family}"),
                "family": family, "value": {"magnitude": magnitude, "unit": "dimensionless"},
                "provenance": {"locator": "caller-declared"}}]
    return merged


class Parameters:
    """Keep ordered component names beside their native physical parameter record.

    Attributes
    ----------
    component_ids : tuple of str
        Component order for all native input and output arrays.
    site_ids : tuple of tuple of str
        Association sites in native order, each (component identifier, site name).
    molar_masses : tuple of float
        Component molar masses in kg/mol, in component_ids order, read from
        the native parameter record.
    charge_numbers : tuple of int
        Component charge numbers in elementary-charge units, in component_ids
        order, read from the native parameter record.

    Notes
    -----
    Prefer ``from_json``, ``from_packets`` or ``from_mapping`` for unit-bearing
    source records. The direct constructor only associates names with an
    existing native record; it does not read a source document.
    """

    __slots__ = ("component_ids", "site_ids", "_native", "_document", "_document_refusal", "_source", "_bounds",
                 "_packet_selection")

    component_ids: tuple[str, ...]
    site_ids: tuple[tuple[str, str], ...]
    _native: _core.Parameters

    def __init__(
        self,
        native: _core.Parameters,
        component_ids: tuple[str, ...],
        site_ids: tuple[tuple[str, str], ...],
    ) -> None:
        """Associate an existing native record with ordered component and site names.

        Parameters
        ----------
        native : _core.Parameters
            Native physical parameters, already expressed in their native units.
        component_ids : tuple of str
            Component order matching ``native``.
        site_ids : tuple of tuple of str
            (Component, site) order matching native association coordinates.

        Notes
        -----
        This constructor assigns the inputs without validating their agreement.
        It retains no source document for later property/ASL serialization.
        """
        self._native = native
        self._bounds: _core.DomainBounds | None = None
        self._document: _core.ParameterDocument | None = None
        self._document_refusal: str | None = None  # why a fit has no document
        self._source: tuple[Mapping[str, object], list[list[Any]], list[tuple[int, Any, str]]] | None = None
        self._packet_selection: tuple[Path, tuple[tuple[str, tuple[str, ...]], ...]] | None = None
        self.component_ids = component_ids
        self.site_ids = site_ids

    @property
    def packet_selection(self) -> tuple[Path, tuple[tuple[str, tuple[str, ...]], ...]] | None:
        """Return the packet root and ordered version/component selection, if recorded."""
        return self._packet_selection

    @property
    def molar_masses(self) -> tuple[float, ...]:  # kg/mol, component_ids order, read from the native record
        """Read the native component molar masses.

        Returns
        -------
        masses : tuple of float
            Field documented with its unit and order in ``Parameters`` Attributes.
        """
        return tuple(self._native.molar_masses)

    @property
    def charge_numbers(self) -> tuple[int, ...]:
        """Read the native component charge numbers in component_ids order."""
        return tuple(self._native.charge_number)

    @classmethod
    def from_json(cls, path: str | Path, *, components: Sequence[str] | None = None) -> Parameters:
        """Read a parameter JSON file and apply native parameter admission.

        Parameters
        ----------
        path : str or pathlib.Path
            Version-1 parameter document; each physical scalar declares its unit.
        components : sequence of str, optional
            Selected component identifiers in desired order; default is file order.

        Returns
        -------
        parameters : epcsaft.parameters.Parameters
            Ordered names, native physical values and retained parameter document.

        Raises
        ------
        ParameterError
            The document or selection is refused by ``from_mapping``.
        OSError
            The file cannot be read.
        json.JSONDecodeError
            The file contains invalid JSON.
        """
        document = cast(Mapping[str, object], json.loads(Path(path).read_text(encoding="utf-8")))
        return cls.from_mapping(document, components=components)

    @classmethod
    def from_packets(cls, root: str | Path, packets: Sequence[tuple[str, Sequence[str]]], *,
                     k_ij: Mapping[tuple[str, str], float] | None = None,
                     l_ij: Mapping[tuple[str, str], float] | None = None) -> Parameters:
        """Load a native parameter set from selected source packets.

        Parameters
        ----------
        root : str or pathlib.Path
            Root used by ``parameter_document``.
        packets : sequence of tuple
            (Packet identifier/version, ordered component identifiers).
        k_ij : mapping of tuple of str to float, optional
            Dimensionless unlike dispersion corrections replacing source pair laws.
        l_ij : mapping of tuple of str to float, optional
            Dimensionless unlike diameter corrections replacing source pair laws.

        Returns
        -------
        parameters : epcsaft.parameters.Parameters
            Admitted native values with names in packet/component selection order.

        Raises
        ------
        ParameterError
            Packet combination or the resulting parameter declaration is refused.
        OSError
            A source packet is unreadable.
        json.JSONDecodeError
            A packet contains invalid JSON.

        Notes
        -----
        Packet combination follows ``parameter_document``; no fitting or adoption
        of undeclared unlike interactions is performed here.
        """
        directory = Path(root).absolute()
        selection = tuple((packet, tuple(components)) for packet, components in packets)
        parameters = cls.from_mapping(parameter_document(directory, selection, k_ij=k_ij, l_ij=l_ij))
        parameters._packet_selection = directory, selection
        return parameters

    @classmethod
    def from_mapping(
        cls, mapping: Mapping[str, object], *, components: Sequence[str] | None = None
    ) -> Parameters:
        """Map a unit-bearing parameter document into native physical parameters.

        Parameters
        ----------
        mapping : mapping of str to object
            ``epcsaft.parameters`` version 1: components, model choices, correlations,
            pair coefficients and association topology. Scalars carry magnitude and
            unit; temperature intervals use K, molar masses kg/mol, and native
            segment/Born diameters Å. Unit conversion is owned by native admission.
        components : sequence of str, optional
            Unique selected identifiers in output order; default is document order.

        Returns
        -------
        parameters : epcsaft.parameters.Parameters
            Admitted native record, ordered component/site names and source document.

        Raises
        ------
        ParameterError
            Unsupported document form, unread fields, duplicate/unknown identifiers,
            invalid units or physical values, unsupported correlations, conflicting
            parameter identities, model choices, pairs or association topology.
        KeyError
            A required nested record field is missing.

        Notes
        -----
        Only the declared selection is materialized; complete participants are
        required for retained cation-mixing terms. Correlations and general-site
        edges retain named identities. Native ``build_parameters`` owns the
        physical domain, units and admitted model families (ALG-PARAMETERS).
        """
        document = deepcopy(_mapping(mapping, "parameter document"))
        if document.get("schema") != "epcsaft.parameters" or document.get("schema_version") != 1:
            raise _core.ParameterError("unsupported parameter document schema")
        if unread := sorted(set(document) - _KEYS):
            raise _core.ParameterError(f"parameter document fields the Engine does not read: {', '.join(unread)}")
        raw_components = _array(document.get("components"), "components")
        component_records: dict[str, Mapping[str, object]] = {}
        for index, item in enumerate(raw_components):
            record = _mapping(item, "components")
            component_id = record.get("component_id")
            if not isinstance(component_id, str) or not component_id:
                raise _core.ParameterError(f"components[{index}].component_id must be a non-empty string")
            if component_id in component_records:
                raise _core.ParameterError(f"duplicate component_id {component_id}")
            component_records[component_id] = record
        available = list(component_records)
        selected = available if components is None else list(components)
        for index, component_id in enumerate(selected):
            if not isinstance(component_id, str) or not component_id:
                raise _core.ParameterError(f"component selection[{index}] must be a non-empty string")
        if len(set(selected)) != len(selected):
            raise _core.ParameterError("duplicate selected component")
        if any(item not in available for item in selected):
            missing = next(item for item in selected if item not in available)
            raise _core.ParameterError(f"unknown component_id {missing}")
        selected_ids = tuple(selected)
        positions = {item: index for index, item in enumerate(selected_ids)}
        entries = _Entries()
        laws: dict[str, tuple[int, Mapping[str, object]]] = {}
        for mixing in _cation_mixing(document, selected):
            indices = [positions[name] for name in (mixing["solvent"], *mixing["cations"], mixing["anion"])]
            for value in _array(mixing["coefficients"], "cation_mixing coefficients"):
                item = _mapping(value, "cation_mixing coefficient")
                if set(item) != {"identity", "family", "value"}:
                    raise ParameterError(f"cation_mixing coefficient keys {sorted(item)}; expected family, identity, value")
                if item.get("family") not in ("cation_pair_mixing", "cation_triple_mixing"):
                    raise ParameterError(f"cation_mixing coefficient family {item.get('family')}; expected cation_pair_mixing or cation_triple_mixing")
                if set(_mapping(item.get("value"), "cation_mixing value")) != {"magnitude", "unit"}:
                    raise ParameterError(f"cation_mixing coefficient {item['identity']} value needs exactly magnitude and unit")
                entries.add(item["identity"], cast(str, item["family"]), indices, item["value"], "cation_mixing", _own(item, value=item["value"]))
        # Document families keep their native field name unless renamed here.
        renamed = {"segment_diameter": "sigma_constant", "ion_specific_suppression_coefficient": "ion_suppression_coefficient"}
        coefficient_families = {"segment_count", "dispersion_energy_over_k", "packing_diameter", "debye_huckel_diameter", "born_diameter",
                                "solvation_factor", "relative_permittivity", "solvent_molar_volume", "dielectric_volume", "dielectric_temperature", "dipole_scaling",
                                "polarizability_scaling", "correlation_integral_parameter", "dipole_moment", "dipole_count",
                                "quadrupole_moment", "quadrupole_count", *renamed}
        for component_id in selected_ids:
            record = component_records[component_id]
            fixed = _mapping(record.get("fixed", {}), f"component/{component_id}/fixed")
            for family in ("molar_mass", "charge_number", "charged_molecule_ion", "born_solvent"):
                if family in fixed:
                    item = _mapping(fixed[family], f"component/{component_id}/{family}")
                    entries.add(item.get("identity", f"component/{component_id}/{family}"), family, (positions[component_id],), item["value"], f"component/{component_id}/{family}", _own(item, value=item["value"]))
            coefficients = _array(record.get("coefficients", ()), f"component/{component_id}/coefficients")
            for item_value in coefficients:
                item = _mapping(item_value, f"component/{component_id}/coefficients")
                family_value = item.get("family")
                if not isinstance(family_value, str) or family_value not in coefficient_families:
                    raise _core.ParameterError(f"unknown component family {family_value} for {item.get('identity')}")
                identity = item.get("identity")
                if not isinstance(identity, str):
                    raise _core.ParameterError(f"component/{component_id}/coefficients has no identity")
                entries.add(identity, renamed.get(family_value, family_value), (positions[component_id],), item["value"], identity, _own(item, value=item["value"]))

        # Keep the subset rule if selection drops every explicitly marked component.
        if selected and _has_born_solvent_declaration(iter(component_records.values())) and not any(e.field == "born_solvent" for e in entries):
            identity = f"component/{selected[0]}/born_solvent"
            entries.add(identity, "born_solvent", (0,), {"magnitude": 0, "unit": "dimensionless"}, identity, None)

        raw_correlations = _array(document.get("correlations", ()), "correlations")
        sigma_term = 0
        permittivity_term = 0
        for correlation_index, item_value in enumerate(raw_correlations):
            item = _mapping(item_value, "correlation")
            component_id = item.get("component_id")
            if not isinstance(component_id, str) or not component_id:
                raise _core.ParameterError(f"correlation[{correlation_index}].component_id must be a non-empty string")
            if component_id not in positions:
                continue
            correlation_id = item.get("correlation_id")
            family_value = item.get("family")
            form_value = item.get("form")
            if not isinstance(family_value, str) or not isinstance(form_value, str):
                raise _core.ParameterError(f"unknown correlation {correlation_id}: family and form must be strings")
            family = family_value
            form = form_value
            correlation_position = (positions[component_id],)
            polynomial = form in {"constant-plus-polynomial-in-temperature", "constant-plus-polynomial-and-reciprocal-in-temperature"}
            if family not in {"segment_diameter", "relative_permittivity"} or not (polynomial or form in {"constant", "constant-plus-sum-of-exponentials"}):
                raise _core.ParameterError(f"unknown correlation {correlation_id}: family {family}, form {form}")
            if form == "constant-plus-sum-of-exponentials" and family != "segment_diameter":
                raise _core.ParameterError(f"unknown correlation form {correlation_id}")
            if polynomial and family != "relative_permittivity":
                raise _core.ParameterError(f"unknown correlation form {correlation_id}")
            if "reciprocal_temperature_coefficient" in item and form != "constant-plus-polynomial-and-reciprocal-in-temperature":
                raise ParameterError(f"{correlation_id}: reciprocal_temperature_coefficient requires constant-plus-polynomial-and-reciprocal-in-temperature")
            base = "sigma_constant" if family == "segment_diameter" else "relative_permittivity"
            constant = _mapping(item.get("constant"), f"{correlation_id}.constant")
            entries.add(constant.get("identity", correlation_id), base, correlation_position, constant["value"], cast(str, correlation_id), _own(item, constant, value=constant["value"]))
            if form == "constant-plus-sum-of-exponentials":
                terms = _array(item.get("terms", ()), f"{correlation_id} terms")
                for term in terms:
                    term_map = _mapping(term, cast(str, correlation_id))
                    amplitude = _mapping(term_map.get("amplitude"), "sigma amplitude")
                    exponent = _mapping(term_map.get("exponent_coefficient"), "sigma exponent")
                    entries.add(amplitude.get("identity"), "sigma_term_amplitude", (sigma_term, positions[component_id]), amplitude["value"], cast(str, correlation_id), _own(term_map, amplitude, value=amplitude["value"]))
                    entries.add(exponent.get("identity"), "sigma_term_exponent", (sigma_term, positions[component_id]), exponent["value"], cast(str, correlation_id), _own(exponent, value=exponent["value"]))
                    sigma_term += 1
            elif polynomial:
                reference = _mapping(item.get("reference_temperature"), "permittivity reference")
                entries.add(f"{correlation_id}/reference_temperature", "permittivity_reference_temperature", correlation_position, reference, cast(str, correlation_id), _own(value=reference))
                terms = _array(item.get("terms", ()), f"{correlation_id} terms")
                for term in terms:
                    term_map = _mapping(term, cast(str, correlation_id))
                    power = term_map.get("power")
                    if not isinstance(power, int):
                        raise _core.ParameterError(f"invalid polynomial power for {correlation_id}")
                    coefficient = _mapping(term_map.get("coefficient"), "permittivity coefficient")
                    entries.add(coefficient.get("identity"), "permittivity_term_coefficient", (permittivity_term, positions[component_id], power), coefficient["value"], cast(str, correlation_id), _own(term_map, coefficient, value=coefficient["value"]))
                    permittivity_term += 1
                if form == "constant-plus-polynomial-and-reciprocal-in-temperature":
                    reciprocal = _mapping(item.get("reciprocal_temperature_coefficient"), "permittivity reciprocal-temperature coefficient")
                    entries.add(reciprocal.get("identity"), "permittivity_reciprocal_temperature_coefficient",
                                (permittivity_term, positions[component_id]), reciprocal["value"], cast(str, correlation_id), _own(reciprocal, value=reciprocal["value"]))
                    permittivity_term += 1

        raw_pairs = _array(document.get("pairs", ()), "pairs")
        pair_fields = {"k_ij", "l_ij", "k_ij_reciprocal_temperature_slope", "k_ij_complement"}
        for index, pair_value in enumerate(raw_pairs):
            pair = _mapping(pair_value, "pair")
            a = pair.get("component_id_a")
            b = pair.get("component_id_b")
            if not isinstance(a, str) or not a:
                raise _core.ParameterError(f"pair[{index}].component_id_a must be a non-empty string")
            if not isinstance(b, str) or not b:
                raise _core.ParameterError(f"pair[{index}].component_id_b must be a non-empty string")
            if a not in positions or b not in positions:
                continue
            pair_entries = _array(pair.get("coefficients", ()), f"pair/{a}/{b} coefficients")
            for item_value in pair_entries:
                item = _mapping(item_value, f"pair/{a}/{b}")
                family_value = item.get("family")
                if not isinstance(family_value, str) or family_value not in pair_fields:
                    raise _core.ParameterError(f"unsupported pair coefficient {item.get('identity')}")
                family = family_value
                pair_index = (positions[a], positions[b])
                identity = item.get("identity")
                if not isinstance(identity, str):
                    raise _core.ParameterError(f"pair/{a}/{b} coefficient has no identity")
                if family != "k_ij_reciprocal_temperature_slope":
                    _scalar(item, family, pair_index, laws, entries)
                else:
                    entries.add(identity, family, pair_index, item["value"], identity, _own(item, value=item["value"]))
                    if "reference_temperature" not in item:
                        raise _core.ParameterError(f"missing reference temperature for {item.get('identity')}")
                    reference = _mapping(item["reference_temperature"], "pair reference temperature")
                    entries.add(f"{identity}/reference_temperature", "k_ij_reference_temperature", pair_index, reference, identity, _own(value=reference))

        families = _array(document.get("model_families", ()), "model_families")
        for item in families:
            kind = _mapping(item, "model_families").get("kind")
            if kind not in ("base", "association", "electrolyte", "permittivity", "polar"):
                raise _core.ParameterError(f"unknown model family kind {kind}")
        electrolyte = _choice(families, "electrolyte", entries)
        permittivity = _choice(families, "permittivity", entries)
        if permittivity == "solvent-volume-weighting":
            record = next(_mapping(item, "permittivity") for item in families if _mapping(item, "permittivity").get("kind") == "permittivity")
            if record.get("normalization", "solvent-normalized") != "solvent-normalized":
                raise ParameterError("solvent-volume-weighting requires solvent-normalized weighting")
            for reference_quantity in ("temperature", "pressure"):
                field = f"solvent_volume_reference_{reference_quantity}"
                value = _mapping(record.get(f"reference_{reference_quantity}"), field)
                entries.add(f"permittivity/{field}", field, (), value, "permittivity", _own(value=value))
        elif permittivity == "solvent-mole-weighting":
            record = next(_mapping(item, "permittivity") for item in families if _mapping(item, "permittivity").get("kind") == "permittivity")
            solvents = _array(record.get("solvents"), "permittivity solvents")
            mode = record.get("normalization")
            if mode not in ("unnormalized", "solvent-normalized"):
                raise ParameterError("explicit permittivity normalization required")
            if not solvents or any(not isinstance(s, str) or s not in component_records for s in solvents):
                raise ParameterError("permittivity solvents must name known components")
            if len(set(cast(Sequence[str], solvents))) != len(solvents):
                raise ParameterError("duplicate permittivity solvent")
            for name in selected_ids:
                if name in solvents:
                    entries.add(f"permittivity/solvent/{name}", "permittivity_solvent", (positions[name],),
                                          {"magnitude": 1, "unit": "dimensionless"}, "permittivity", None)
            entries.add("permittivity/normalization", "permittivity_normalization", (),
                                  {"magnitude": int(mode == "solvent-normalized"), "unit": "dimensionless"}, "permittivity", None)
        base = _choice(families, "base", entries)
        association = _choice(families, "association", entries)
        polar = _choice(families, "polar", entries, "none")  # optional family (ADR 0011)
        electrolyte_record = next(_mapping(item, "electrolyte family") for item in families if _mapping(item, "electrolyte family").get("kind") == "electrolyte")
        if electrolyte in ("born", "msa-born"):
            for name, field in (("c_shell", "born_c_shell"), ("c_dielectric", "born_c_dielectric")):
                if name not in electrolyte_record:
                    raise _core.ParameterError(f"missing electrolyte/{name}")
                entries.add(f"model/electrolyte/{name}", field, (), {"magnitude": electrolyte_record[name], "unit": "dimensionless"}, "model/electrolyte", None)
                entries.scalars.append((len(entries) - 1, electrolyte_record, name))
        model_coefficients = _array(document.get("model_coefficients", ()), "model_coefficients")
        for item_value in model_coefficients:
            item = _mapping(item_value, "model coefficient")
            family_value = item.get("family")
            if family_value == "ionic_region_relative_permittivity":
                field = "ionic_region_relative_permittivity"
            elif family_value == "ion_fraction_suppression_coefficient":
                field = "ion_suppression_coefficient"
            else:
                raise _core.ParameterError(f"unknown model coefficient {item.get('identity')}")
            entries.add(item.get("identity"), field, (), item["value"], cast(str, item.get("identity")), _own(item, value=item["value"]))

        topology = _mapping(document.get("topology", {}), "topology")
        presets = topology.get("presets", ())
        if isinstance(presets, Sequence) and not isinstance(presets, (str, bytes)) and presets:
            raise _core.ParameterError("topology.presets is not supported")
        site_ids: list[tuple[str, str]] = []
        site_component: list[int] = []
        site_multiplicity: list[int] = []
        sites = _array(topology.get("sites", ()), "topology.sites")
        for index, item_value in enumerate(sites):
            item = _mapping(item_value, "topology site")
            component_id = item.get("component_id")
            site_id = item.get("site_id")
            if not isinstance(component_id, str) or not component_id:
                raise _core.ParameterError(f"topology site[{index}].component_id must be a non-empty string")
            if not isinstance(site_id, str) or not site_id:
                raise _core.ParameterError(f"topology site[{index}].site_id must be a non-empty string")
            if component_id not in positions:
                continue
            site_key = (component_id, site_id)
            if site_key in site_ids:
                raise _core.ParameterError(f"duplicate topology site {site_key}")
            entries.cite(_own(item))
            site_ids.append(site_key)
            site_component.append(positions[component_id])
            site_multiplicity.append(cast(int, item.get("multiplicity")))
            # Pathway block (weight w or 1 - w) and the symmetric reactive-site correction; build_parameters checks both.
            block = {"weighted": 1, "complement": 2}.get(cast(str, item.get("pathway")), 0)  # 0 is refused natively
            for field, key, magnitude in (("site_pathway", "pathway", block),
                                          ("site_correction", "symmetric_reactive_site_correction", 1)):
                if item.get(key):
                    marker = {"magnitude": magnitude, "unit": "dimensionless"}
                    entries.add(f"topology/{component_id}/{site_id}/{key}", field, (len(site_ids) - 1,), marker, key, None)
        site_positions = {pair: index for index, pair in enumerate(site_ids)}
        edges = _array(topology.get("edges", ()), "topology.edges")
        selected_edges: list[tuple[tuple[int, int], Mapping[str, object], Mapping[str, object]]] = []
        association_identities: dict[str, tuple[str, tuple[int, int]]] = {}
        for index, item_value in enumerate(edges):
            edge = _mapping(item_value, "topology edge")
            endpoint_a = _mapping(edge.get("endpoint_a"), "topology endpoint")
            endpoint_b = _mapping(edge.get("endpoint_b"), "topology endpoint")
            first_component_id = endpoint_a.get("component_id")
            first_site_id = endpoint_a.get("site_id")
            second_component_id = endpoint_b.get("component_id")
            second_site_id = endpoint_b.get("site_id")
            for value, name in ((first_component_id, "endpoint_a.component_id"),
                                (first_site_id, "endpoint_a.site_id"),
                                (second_component_id, "endpoint_b.component_id"),
                                (second_site_id, "endpoint_b.site_id")):
                if not isinstance(value, str) or not value:
                    raise _core.ParameterError(f"topology edge[{index}].{name} must be a non-empty string")
            first = (cast(str, first_component_id), cast(str, first_site_id))
            second = (cast(str, second_component_id), cast(str, second_site_id))
            if first[0] not in positions or second[0] not in positions:
                continue
            if first not in site_positions or second not in site_positions:
                raise _core.ParameterError(f"missing topology site {(first if first not in site_positions else second)[0]}/{(first if first not in site_positions else second)[1]}")
            source = _mapping(edge.get("source"), "topology edge source")
            edge_index = (site_positions[first], site_positions[second])
            selected_edges.append((edge_index, edge, source))
            if source.get("kind") != "explicit":
                continue
            if "volume_correction" in edge:
                raise _core.ParameterError(f"unconsumed volume_correction on explicit edge {first}/{second}")
            energy = _mapping(edge.get("energy_over_k"), "association energy")
            volume = _mapping(edge.get("volume"), "association volume")
            if not isinstance(energy.get("identity"), str) or not isinstance(volume.get("identity"), str):
                raise _core.ParameterError("association edge identities must be strings")
            for record, family in ((energy, "energy_over_k"), (volume, "volume")):
                identity = cast(str, record.get("identity"))
                # One temperature law may own several edges (one coordinate); a constant's identity names one edge.
                if identity in association_identities and "temperature_law" not in record:
                    raise _core.ParameterError(f"duplicate association identity {identity}")
                association_identities.setdefault(identity, (family, edge_index))

        def resolve_inputs(values: Sequence[object], family: str) -> list[tuple[int, int]]:
            if missing := [value for value in values if value not in association_identities]:
                raise _core.ParameterError(f"missing association input {missing[0]}")
            found = [association_identities[cast(str, value)] for value in values]
            if any(item[0] != family for item in found):
                raise _core.ParameterError(f"association {family} input has wrong family")
            return [item[1] for item in found]

        # Emit only after all explicit identities exist, including forward self-edge references.
        for edge_index, edge, source in selected_edges:
            kind = source.get("kind")
            if kind == "explicit":
                energy = _mapping(edge.get("energy_over_k"), "association energy")
                volume = _mapping(edge.get("volume"), "association volume")
                entries.cite(_own(edge, source))
                _scalar(energy, "association_energy_over_k", edge_index, laws, entries)
                _scalar(volume, "association_volume", edge_index, laws, entries)
            elif kind == "combining-rule":
                inputs = _mapping(source.get("inputs"), "combining rule inputs")
                energy_inputs = inputs.get("energy_over_k")
                volume_inputs = inputs.get("volume")
                if not isinstance(energy_inputs, Sequence) or not isinstance(volume_inputs, Sequence) or len(energy_inputs) != 2 or len(volume_inputs) != 2:
                    raise _core.ParameterError("combining rule requires two self edges")
                self_energy = resolve_inputs(energy_inputs, "energy_over_k")
                self_volume = resolve_inputs(volume_inputs, "volume")
                if self_energy != self_volume:
                    raise _core.ParameterError(f"association inputs disagree for {source.get('rule_id')}")
                entries.add(source.get("rule_id"), "association_combining_rule", [*edge_index, *self_energy[0], *self_energy[1]],
                                      {"magnitude": 0.0, "unit": "dimensionless"}, "association combining rule", _own(edge, source, inputs))
                if "volume_correction" in edge:
                    _scalar(_mapping(edge["volume_correction"], "volume correction"), "association_volume_correction", edge_index, laws, entries)
            else:
                raise _core.ParameterError(f"unknown association edge source {kind}")

        # One unordered component pair whose unlike site edges are all inactive (preserved model, not proven absence).
        declared: set[frozenset[str]] = set()
        for index, value in enumerate(_array(topology.get("no_cross_association", ()), "no_cross_association")):
            item = _mapping(value, "no_cross_association")
            a, b = str(item.get("component_id_a")), str(item.get("component_id_b"))
            if unknown := {a, b} - set(component_records):
                raise ParameterError(f"no_cross_association[{index}]: unknown components {sorted(unknown)}")
            if a == b:
                raise ParameterError(f"no_cross_association[{index}]: {a} paired with itself")
            if frozenset((a, b)) in declared:
                raise ParameterError(f"no_cross_association[{index}]: {a}/{b} declared twice")
            if "provenance" not in item:
                raise ParameterError(f"no_cross_association[{index}]: {a}/{b} has no provenance")
            declared.add(frozenset((a, b)))
            if a in positions and b in positions:
                ab, zero = (positions[a], positions[b]), {"magnitude": 0.0, "unit": "dimensionless"}
                entries.add(f"no_cross_association/{a}/{b}", "no_cross_association", ab, zero, a, _own(item))

        if "pathway_weight" in document:
            weight = _mapping(document["pathway_weight"], "pathway_weight")
            loading = _mapping(weight.get("loading"), "pathway_weight.loading")
            ends = [positions.get(cast(str, loading.get(end)), -1) for end in ("numerator", "denominator")]
            if -1 in ends:
                raise ParameterError("pathway_weight loading needs two selected components")
            zero = {"magnitude": 0.0, "unit": "dimensionless"}
            entries.add("pathway_weight/loading", "pathway_loading", ends, zero, "pathway_weight", _own(weight, loading))
            terms = ("intercept", "loading_slope", "temperature_slope")
            for value in _array(weight.get("coefficients"), "pathway_weight coefficients"):
                item = _mapping(value, "pathway_weight coefficient")
                if item.get("family") not in terms:
                    raise ParameterError(f"unknown pathway_weight coefficient {item.get('family')}")
                term = terms.index(cast(str, item["family"]))
                entries.add(item.get("identity"), "pathway_weight", (term,), item["value"], "pathway_weight", _own(item, value=item["value"]))

        native_document = _core.ParameterDocument()
        native_document.component_ids = list(selected_ids)
        native_document.site_ids = [f"{component}/{site}" for component, site in site_ids]
        native_document.site_component = site_component
        native_document.site_multiplicity = site_multiplicity
        native_document.base_choice = base
        native_document.association_choice = association
        native_document.electrolyte_choice = electrolyte
        native_document.ionic_dispersion_choice = str(electrolyte_record.get("ionic_dispersion", ""))
        native_document.permittivity_choice = permittivity
        native_document.polar_choice = polar
        native_document.entries = entries
        result = cls(_core.build_parameters(native_document), selected_ids, tuple(site_ids))
        bounds = []
        own_domains = cast(list[Any], document.get("domains", []))
        own_ids = {d["domain_id"] for d in own_domains}
        own_document_wide = own_ids - {source["domain_id"] for source in _sources(document)} if own_ids else set()
        own_cited = {domain_id for _, domain_id in entries.cited}
        intensive_bounds = set()  # one packet may be selected more than once
        own_source = {"packet": document.get("document_id", ""), "domains": own_domains,
                      "components": component_records}
        for bound_source in [own_source, *cast(Any, document.get("materialization", []))]:
            packet = bound_source.get("packet", "")
            chosen = set(bound_source["components"]) & set(selected_ids)
            document_wide = own_document_wide if bound_source is own_source else set(bound_source.get("document_wide_domains", ()))
            for domain in bound_source.get("domains", []):
                domain_id = domain["domain_id"]
                if domain.get("kind") == "unknown" or (bound_source is not own_source and domain_id in own_ids):
                    continue
                cited = domain_id in own_cited if bound_source is own_source else (packet, domain_id) in entries.cited
                for field, quantity in (("temperature", _core.DomainQuantity.Temperature),
                                        ("pressure", _core.DomainQuantity.Pressure),
                                        ("solute_molality", _core.DomainQuantity.SoluteMolality),
                                        ("ionic_strength", _core.DomainQuantity.IonicStrength),
                                        ("ion_mole_fraction", _core.DomainQuantity.IonMoleFraction)):
                    for suffix, limit in (("min", _core.DomainLimit.Minimum), ("max", _core.DomainLimit.Maximum)):
                        if (key := f"{field}_{suffix}") not in domain:
                            continue
                        fraction = field == "ion_mole_fraction"
                        intensive = field in ("temperature", "pressure")
                        if intensive and not (cited or (chosen and domain_id in document_wide)):
                            continue
                        if not intensive and not chosen:
                            continue
                        if not intensive and not fraction and domain.get("solvent") not in selected_ids:
                            continue
                        values = domain[key] if field == "solute_molality" else {"": domain[key]}
                        for solute, value in values.items():
                            names = [] if intensive else [solute] if solute else domain.get("ionic_strength_solutes", [])
                            indices = [selected_ids.index(n) for n in names if n in chosen]
                            if not intensive and not fraction and not indices:
                                continue
                            unit = "dimensionless" if fraction else domain.get(f"{field}_unit", "")
                            if isinstance(value, Mapping):
                                value, unit = value["magnitude"], value["unit"]
                            if intensive:
                                if (bound := (packet, domain_id, key, value, unit)) in intensive_bounds:
                                    continue
                                intensive_bounds.add(bound)
                            bounds.append(_core.DomainBound(packet, domain_id, solute,
                                unit, quantity, limit,
                                0 if intensive or fraction else selected_ids.index(domain["solvent"]), indices, value))
        if bounds:
            result._bounds = _core.admit_domains(result._native, bounds)
        result._document = native_document
        result._source = (document, entries.values, entries.scalars)
        return result


def document_mapping(parameters: Parameters) -> Mapping[str, object]:
    """Return the retained parameter document in unit-bearing JSON form.

    Source units, metadata and unfitted values are preserved. Fitted magnitudes
    come from the native retained document, whose rebuild is checked by
    ``fitted_document``. Component selections are not part of the document: they
    travel as an ordered species list and must be reapplied with ``components=``
    on reload.

    Parameters
    ----------
    parameters : Parameters
        Original or fitted parameters with a retained source document.

    Returns
    -------
    mapping : Mapping[str, object]
        Independent copy accepted by ``Parameters.from_mapping``.

    Raises
    ------
    ValueError
        The document has a stored refusal cause, or no source mapping exists.
    """
    if parameters._document is None or parameters._source is None:
        raise ValueError(parameters._document_refusal or "parameters have no retained source document")
    document, values, scalars = deepcopy(parameters._source)
    for entry, declarations in zip(parameters._document.entries, values, strict=True):
        if float(declarations[0]["magnitude"]).hex() == entry.magnitude.hex():
            continue
        for value in declarations:
            value["magnitude"] = entry.magnitude
            if value["unit"] != entry.unit:
                value["unit"] = entry.unit
    for index, record, key in scalars:
        record[key] = values[index][0]["magnitude"]
    return document


def _record_document(parameters: Parameters) -> _core.ParameterDocument:
    """Return the retained document an ASL record serializes, or raise why there is none."""
    if parameters._document is None:
        raise ValueError(f"ASL record: {parameters._document_refusal or 'parameters built without a parameter document'}")
    return parameters._document
