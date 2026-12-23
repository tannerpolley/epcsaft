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
from collections.abc import Iterable, Iterator, Mapping, Sequence
from copy import deepcopy
from pathlib import Path
from typing import Any, cast

from . import _core
from ._declarations import array as _array, enum_members as _enum_members, mapping as _mapping, set_fields as _set_fields

ParameterError = _core.ParameterError
OutsideDomain = _core.OutsideDomain


class DomainWarning(UserWarning):
    """A returned calculation exceeds one or more declared parameter domain bounds."""


def _warn_domains(violations: list[OutsideDomain]) -> None:
    message = "; ".join(f"{r.packet}/{r.domain_id}: {r.variable}={r.value:g} {r.side} {r.bound:g} {r.unit}"
                        for r in violations)
    warnings.warn(message, DomainWarning, skip_file_prefixes=(str(Path(__file__).parent),))


# Top-level keys: those read below, record metadata, and records the caller reads (reaction sets come from the caller).
_KEYS = {*"schema schema_version components transport influence correlations pairs groups charge_graph model_families model_coefficients topology".split(),
         *"document_id document_version purpose sources domains materialization".split(),
         *"reaction_correlations empirical_density_correction cation_mixing ion_mixing pathway_weight".split()}


def _records(value: object, name: str) -> Iterator[Mapping[str, Any]]:
    return (_mapping(item, name) for item in _array(value, name))


def _text(record: Mapping[str, Any], key: str, name: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value:
        raise ParameterError(f"{name}.{key} must be a non-empty string")
    return value


def _walk_mappings(value: object) -> Iterator[Mapping[str, Any]]:
    children: Iterable[object]
    if isinstance(value, Mapping):
        yield value
        children = value.values()
    elif isinstance(value, (list, tuple)):
        children = value
    else:
        return
    for child in children:
        yield from _walk_mappings(child)


def _has_born_solvent_declaration(records: Iterator[Mapping[str, object]]) -> bool:
    return any(isinstance(fixed := record.get("fixed"), Mapping) and "born_solvent" in fixed for record in records)


def _sources(value: object) -> Iterator[dict[str, Any]]:
    for record in _walk_mappings(value):
        provenance = record.get("provenance")
        for source in provenance if isinstance(provenance, (list, tuple)) else (provenance,):
            if isinstance(source, Mapping) and isinstance(source.get("domain_id"), str):
                yield cast(dict[str, Any], source)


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

    def add(self, identity: object, field: str, index: Sequence[int], value: object, name: object, declared: object, *,
            repeat_of: str | None = None) -> None:
        """Append one scalar; ``declared`` is what the document declares it with, None for a value the reader supplies."""
        self.cite(declared)
        if repeat_of is not None:
            slot = next(i for i, entry in enumerate(self) if entry.identity == repeat_of and entry.field == field)
            self.values[slot].append(value)
            return
        if not isinstance(identity, str):
            raise ParameterError(f"{name} has no parameter identity")
        item = _mapping(value, f"{name}.value")
        magnitude, unit = item.get("magnitude"), item.get("unit")
        if not isinstance(unit, str) or magnitude is None:
            raise ParameterError(f"{name}.value must contain magnitude and unit")
        self.append(_set_fields(_core.ParameterEntry(), identity=identity, field=field, index=list(index),
                                magnitude=magnitude, unit=unit))
        self.values.append([value])


    def coefficient(
        self, record: Mapping[str, Any], field: str, index: Sequence[int], *,
        owner: Mapping[str, Any] | None = None, name: str | None = None, identity: str | None = None,
        repeat: bool | None = None, temperature_law: bool | None = None,
    ) -> None:
        label = name or record.get("identity") or field
        value = record.get("value") if temperature_law else record["value"]
        key = record.get("identity", identity)
        self.add(key, field, index, value, label, _own(owner, record, value=value), repeat_of=key if repeat else None)

    def marker(
        self, identity: object, field: str, index: Sequence[int], magnitude: float, declared: object = None
    ) -> None:
        self.add(identity, field, index, {"magnitude": magnitude, "unit": "dimensionless"}, identity, declared)

_ASSOCIATION_CORRECTIONS = ("volume_correction", "energy_correction")


def _property_entries(document: Mapping[str, Any], positions: Mapping[str, int],
                      entries: _Entries, fingerprint: str, source: str) -> None:
    metadata = ("source_id", "locator", "domain", "eos_basis")
    for kind in ("transport", "influence"):
        seen: set[tuple[str, tuple[str, ...], bool]] = set()
        for row in _records(document.get(kind, ()), kind):
            if set(row) - {*metadata, "components", "form", "coefficients", "mixture_rule", "eos_fingerprint", "origin_eos_fingerprint"}:
                raise ParameterError(f"unknown {kind} declaration field")
            ids = _array(row.get("components"), kind)
            if not 1 <= len(ids) <= 2 or not all(isinstance(v, str) for v in ids):
                raise ParameterError(f"invalid {kind} component IDs")
            if _text(row, "eos_fingerprint", kind) != source:
                raise ParameterError(f"{kind} stale EOS fingerprint")
            if any(v not in positions for v in ids):
                if any(v not in {c["component_id"] for c in document["components"]} for v in ids):
                    raise ParameterError(f"undeclared {kind} partner")
                continue
            form = _text(row, "form", kind)
            fields = [_text(row, key, kind) for key in metadata]
            fields.append(_text(row, "mixture_rule", kind) if "mixture_rule" in row else "")
            if any("|" in field for field in fields):
                raise ParameterError(f"invalid {kind} source field")
            domain: Mapping[str, Any] = next((d for d in document.get("domains", ()) if d["domain_id"] == fields[2]), {})
            limits = []
            for quantity in ("temperature", "pressure"):
                for side in ("min", "max"):
                    bound = domain.get(f"{quantity}_{side}")
                    if bound is None:
                        limits.append("")
                        continue
                    magnitude, unit = ((bound["magnitude"], bound["unit"]) if isinstance(bound, Mapping)
                                       else (bound, domain.get(f"{quantity}_unit", "")))
                    limits.append(f"{magnitude}:{unit}")
            origin = _text(row, "origin_eos_fingerprint", kind) if "origin_eos_fingerprint" in row else source
            identity = "|".join([*fields, ",".join(limits), origin, fingerprint])
            coefficients = _mapping(row.get("coefficients"), kind)
            if not coefficients:
                raise ParameterError(f"missing {kind} coefficients")
            correction = "xi" in coefficients or "beta" in coefficients
            key = form, tuple(ids), correction
            if key in seen or (correction and len(coefficients) != 1):
                raise ParameterError(f"duplicate or mixed {kind} row")
            seen.add(key)
            for slot, value in coefficients.items():
                if (not isinstance(slot, str) or set(_mapping(value, slot)) != {"magnitude", "unit"}
                        or not isinstance(value["magnitude"], (int, float)) or isinstance(value["magnitude"], bool)):
                    raise ParameterError(f"invalid {kind} coefficient {slot}")
                entries.add(identity, f"{kind}.{form}.{slot}", [positions[v] for v in ids], value, slot, row)


def _scalar(item: Mapping[str, object], field: str, index: Sequence[int], laws: dict[str, tuple[int, Mapping[str, object]]],
            entries: _Entries) -> None:
    """One scalar record. Laws and association corrections are numbered by identity."""
    identity = item.get("identity")
    if not isinstance(identity, str):
        raise _core.ParameterError(f"{field} record has no identity")
    if ("value" in item) == ("temperature_law" in item):
        raise _core.ParameterError(f"{identity} needs exactly one of value or temperature_law")
    if "value" in item and field not in ("association_volume_correction", "association_energy_correction", "mixing_a_phi"):
        entries.coefficient(item, field, index)
        return
    number, first = laws.setdefault(identity, (len(laws), item))
    if first is not item and _unstamped(first) != _unstamped(item):
        raise ParameterError(f"conflicting declarations of {identity}")
    if "value" in item:
        entries.coefficient(item, field, (number, *index))
        return
    law = _mapping(item["temperature_law"], f"{identity}.temperature_law")
    if law.get("form") != "polynomial-plus-reciprocal-temperature":
        raise ParameterError(f"unknown temperature law form {law.get('form')} for {identity}")
    reference = law.get("reference_temperature")
    entries.add(identity, f"{field}_temperature_law", (number, *index), reference, identity, _own(item, law, value=reference))
    for term in _records(law.get("terms", ()), f"{identity} terms"):
        power = term.get("power")
        if not isinstance(power, int) or isinstance(power, bool) or power < 0:
            raise ParameterError(f"invalid temperature law power {power} for {identity}")
        coefficient = _mapping(term.get("coefficient"), f"{identity} coefficient")
        entries.coefficient(
            coefficient, "temperature_law_coefficient", (number, power), owner=term,
            name=identity, repeat=first is not item, temperature_law=True,
        )
    if "reciprocal_temperature_slope" in law:
        slope = _mapping(law["reciprocal_temperature_slope"], f"{identity} reciprocal slope")
        entries.coefficient(
            slope, "temperature_law_reciprocal_slope", (number,), name=identity,
            repeat=first is not item, temperature_law=True,
        )



_FAMILY_DEFAULTS = dict.fromkeys(("base", "association", "electrolyte", "permittivity")) | {"polar": "none"}
_VOLUME_WEIGHTED_CHOICES = ("solvent-volume-weighting", "solvent-volume-weighting-ion-specific-suppression")
_LOCAL_FIELD = ("local-field-density", "local-field-density-ion-suppression")
_LOCAL_PAIRS = {"local_field_cross_even", "local_field_cross_odd", "local_field_suppression_volume",
                "born_shell_loading_volume", "born_shell_thickness"}
_FIELDS = {
    "component": dict.fromkeys(
        ("segment_count dispersion_energy_over_k packing_diameter debye_huckel_diameter born_diameter msa_diameter "
         "solvation_factor relative_permittivity solvent_molar_volume dielectric_volume dielectric_temperature "
         "dipole_scaling polarizability_scaling correlation_integral_parameter dipole_moment dipole_count "
         "quadrupole_moment quadrupole_count local_field_dipole local_field_polarizability "
         "local_field_reducing_volume local_field_b local_field_d local_field_e local_field_reference_temperature").split()
    ) | {"segment_diameter": "sigma_constant", "ion_specific_suppression_coefficient": "ion_suppression_coefficient"},
    "model": {"born_shell_dielectric_fraction": None, "ionic_region_relative_permittivity": None, "ion_fraction_suppression_coefficient": "ion_suppression_coefficient"},
    "pair": dict.fromkeys(("k_ij", "l_ij", "k_ij_qq", "k_ij_mu_q", "k_ij_reciprocal_temperature_slope",
                           "k_ij_complement", "ion_solvent_suppression_coefficient", *_LOCAL_PAIRS)),
    "cation_mixing": dict.fromkeys(("cation_pair_mixing", "cation_triple_mixing")),
    "pathway_weight": dict.fromkeys(("intercept", "loading_slope", "temperature_slope")),
}
_POLYNOMIAL = "constant-plus-polynomial-in-temperature"
_RECIPROCAL = "constant-plus-polynomial-and-reciprocal-in-temperature"
_EXPONENTIAL = "constant-plus-sum-of-exponentials"
_CORRELATIONS = {
    "segment_diameter": ("sigma_constant", ("constant", _EXPONENTIAL)),
    "relative_permittivity": ("relative_permittivity", ("constant", _POLYNOMIAL, _RECIPROCAL)),
}
_ASSOCIATION_FIELDS = {"energy_over_k": "association_energy_over_k", "volume": "association_volume"}
_DOMAIN_QUANTITIES = _enum_members(_core.DomainQuantity, "temperature pressure solute_molality ionic_strength ion_mole_fraction")
_FIELD_ERRORS = {
    "component": "unknown component family {family} for {identity}",
    "pair": "unsupported pair coefficient {identity}",
    "pathway_weight": "unknown pathway_weight coefficient {family}",
    "cation_mixing": "cation_mixing coefficient family {family}; expected cation_pair_mixing or cation_triple_mixing",
    "model": "unknown model coefficient {identity}",
}


def _field(record: Mapping[str, object], group: str) -> str:
    family = record.get("family")
    fields = _FIELDS[group]
    if not isinstance(family, str) or family not in fields:
        raise ParameterError(_FIELD_ERRORS[group].format(family=family, identity=record.get("identity")))
    if family.startswith(("local_field_", "born_shell_")) or family in ("dipole_moment", "dipole_count", "quadrupole_moment", "quadrupole_count", "k_ij_qq", "k_ij_mu_q"):
        if "value" not in record or {"temperature_law", "slope", "reciprocal_temperature_slope", "reference_temperature"} & record.keys():
            raise ParameterError(f"{family} requires a constant value")
    return fields[family] or family


def _association_volume_scale(record: Mapping[str, Any], choice: str) -> str | None:
    if "association_volume_scale" not in record:
        return None
    scale = record["association_volume_scale"]
    if not isinstance(scale, str) or scale not in ("sigma-cubed", "diameter-cubed"):
        raise ParameterError(f"unknown association_volume_scale {scale}")
    if choice == "none":
        raise ParameterError("association_volume_scale requires general-site association")
    return scale


def _family_records(document: Mapping[str, Any]) -> dict[str, Mapping[str, Any]]:
    records: dict[str, Mapping[str, Any]] = {}
    for record in _records(document.get("model_families", ()), "model_families"):
        kind = record.get("kind")
        if not isinstance(kind, str) or kind not in _FAMILY_DEFAULTS:
            raise ParameterError(f"unknown model family kind {kind}")
        if kind in records:
            raise ParameterError(f"duplicate model choice {kind}")
        if "dipole_chain_policy" in record and (kind != "polar" or not isinstance(record["dipole_chain_policy"], str)):
            raise ParameterError("dipole_chain_policy must be a polar model choice string")
        records[kind] = record
    return records


def _selector(entries: _Entries, field: str, identity: str, index: tuple[int, ...], value: object,
              choices: tuple[str, ...]) -> None:
    if not isinstance(value, str) or value not in choices:
        raise ParameterError(f"missing or invalid {identity}")
    entries.marker(identity, field, index, choices.index(value))


def _neutral_local_selection(document: Mapping[str, Any], selected: set[str]) -> bool:
    def charged(record: Mapping[str, Any]) -> bool:
        return bool(record.get("fixed", {}).get("charge_number", {}).get("value", {}).get("magnitude"))

    return (any(r.get("choice") in _LOCAL_FIELD for r in document["model_families"])
            and any(charged(c) for c in document["components"])
            and not any(charged(c) for c in document["components"] if c["component_id"] in selected))


def _canonical_pairs(document: Mapping[str, Any]) -> None:
    for pair in document.get("pairs", ()):
        if not any(c.get("family") in _LOCAL_PAIRS for c in pair.get("coefficients", ())):
            continue
        a, b = pair["component_id_a"], pair["component_id_b"]
        if a > b:
            pair["component_id_a"], pair["component_id_b"] = b, a
        for item in pair["coefficients"]:
            if item["family"] == "local_field_cross_odd":
                value = item["value"]
                odd = value["magnitude"]
                value["magnitude"] = 0.0 if odd == 0 else -odd if a > b else odd


def _model_families(document: Mapping[str, Any], entries: _Entries, positions: Mapping[str, int],
                    component_records: Mapping[str, object]) -> dict[str, str]:
    records = _family_records(document)
    choices = {}
    for kind, default in _FAMILY_DEFAULTS.items():
        record = records.get(kind, {})
        choice = record.get("choice", default)
        if not isinstance(choice, str) or (kind == "polar" and not choice):
            raise ParameterError(f"unknown {kind} model choice {choice}")
        choices[f"{kind}_choice"] = choice
        if kind == "polar" and "dipole_chain_policy" in record:
            choices["dipole_chain_policy"] = record["dipole_chain_policy"]
        if kind == "association" and (scale := _association_volume_scale(record, choice)) is not None:
            choices["association_volume_scale"] = scale
        entries.cite(_own(record))
    electrolyte = records["electrolyte"]
    choices["ionic_dispersion_choice"] = str(electrolyte.get("ionic_dispersion", ""))
    permittivity = records["permittivity"]
    mode = permittivity.get("normalization")
    match choices["permittivity_choice"]:
        case choice if choice in _VOLUME_WEIGHTED_CHOICES:
            if permittivity.get("normalization", "solvent-normalized") != "solvent-normalized":
                raise ParameterError(f"{choice} requires solvent-normalized weighting")
            for quantity in ("temperature", "pressure"):
                field = f"solvent_volume_reference_{quantity}"
                value = _mapping(permittivity.get(f"reference_{quantity}"), field)
                entries.add(f"permittivity/{field}", field, (), value, "permittivity", value)
        case "solvent-mole-weighting":
            solvents = _array(permittivity.get("solvents"), "permittivity solvents")
            if mode not in ("unnormalized", "solvent-normalized"):
                raise ParameterError("explicit permittivity normalization required")
            if not solvents or any(not isinstance(s, str) or s not in component_records for s in solvents):
                raise ParameterError("permittivity solvents must name known components")
            if len(set(solvents)) != len(solvents):
                raise ParameterError("duplicate permittivity solvent")
            for name, index in positions.items():
                if name in solvents:
                    entries.marker(f"permittivity/solvent/{name}", "permittivity_solvent", (index,), 1)
            entries.marker("permittivity/normalization", "permittivity_normalization", (), magnitude=int(mode == "solvent-normalized"))
    local = choices["permittivity_choice"] in _LOCAL_FIELD
    neutral_selection = _neutral_local_selection(document, set(positions))
    if local:
        for key in ("solvents", "normalization", "reference_temperature", "reference_pressure"):
            if key in permittivity:
                raise ParameterError(f"unconsumed legacy permittivity/{key} on local-field model")
        _selector(entries, "local_field_reduction", "model/permittivity/local_field_reduction", (),
                  permittivity.get("local_field_reduction"), ("partial-density", "common-reduced-density"))
        if any(name in electrolyte for name in ("c_shell", "c_dielectric")):
            raise ParameterError("unconsumed legacy Born shell declaration")
        if neutral_selection:
            choices.update(electrolyte_choice="none", ionic_dispersion_choice="")
    elif "local_field_reduction" in permittivity:
        raise ParameterError("unconsumed local_field_reduction")
    if "born_work_form" in electrolyte and not neutral_selection:
        if not local or choices["electrolyte_choice"] not in ("born", "msa-born"):
            raise ParameterError("unconsumed born_work_form")
        _selector(entries, "born_work_form", "model/electrolyte/born_work_form", (),
                  electrolyte["born_work_form"], ("legacy", "direct-gas-safe", "c1-shell"))
    elif not local and choices["electrolyte_choice"] in ("born", "msa-born"):
        for name in ("c_shell", "c_dielectric"):
            if name not in electrolyte:
                raise ParameterError(f"missing electrolyte/{name}")
            entries.marker(f"model/electrolyte/{name}", f"born_{name}", (), magnitude=electrolyte[name])
            entries.scalars.append((len(entries) - 1, electrolyte, name))
    for item in _records(document.get("model_coefficients", ()), "model coefficients"):
        if not (neutral_selection and item.get("family") == "born_shell_dielectric_fraction"):
            entries.coefficient(item, _field(item, "model"), ())
    return choices


def _correlations(document: Mapping[str, Any], entries: _Entries, positions: Mapping[str, int]) -> None:
    sigma_term = permittivity_term = 0
    for index, item in enumerate(_records(document.get("correlations", ()), "correlation")):
        component = _text(item, "component_id", f"correlation[{index}]")
        if component not in positions:
            continue
        position = positions[component]
        identity, family, form = (item.get(key) for key in ("correlation_id", "family", "form"))
        if not isinstance(family, str) or family not in _CORRELATIONS or form not in _CORRELATIONS[family][1]:
            raise ParameterError(f"unknown correlation {identity}: family {family}, form {form}")
        reciprocal_key = "reciprocal_temperature_coefficient"
        if reciprocal_key in item and form != _RECIPROCAL:
            raise ParameterError(f"{identity}: {reciprocal_key} requires {_RECIPROCAL}")
        constant = _mapping(item.get("constant"), f"{identity}.constant")
        entries.coefficient(constant, _CORRELATIONS[family][0], (position,), owner=item, identity=identity, name=identity)
        if form == "constant":
            continue
        if form == _EXPONENTIAL:
            for term in _records(item.get("terms", ()), str(identity)):
                for key, field, owner in (("amplitude", "sigma_term_amplitude", term), ("exponent_coefficient", "sigma_term_exponent", None)):
                    entries.coefficient(_mapping(term.get(key), key), field, (sigma_term, position), owner=owner, name=identity)
                sigma_term += 1
            continue
        reference = _mapping(item.get("reference_temperature"), "permittivity reference")
        entries.add(f"{identity}/reference_temperature", "permittivity_reference_temperature", (position,), reference, identity, reference)
        for term in _records(item.get("terms", ()), f"{identity} terms"):
            power = term.get("power")
            if not isinstance(power, int):
                raise ParameterError(f"invalid polynomial power for {identity}")
            coefficient = _mapping(term.get("coefficient"), "permittivity coefficient")
            entries.coefficient(coefficient, "permittivity_term_coefficient", (permittivity_term, position, power), owner=term, name=identity)
            permittivity_term += 1
        if form == _RECIPROCAL:
            coefficient = _mapping(item.get(reciprocal_key), f"permittivity {reciprocal_key}")
            entries.coefficient(coefficient, f"permittivity_{reciprocal_key}", (permittivity_term, position), name=identity)
            permittivity_term += 1


def _groups(value: object, entries: _Entries, positions: Mapping[str, int],
            sites: Mapping[tuple[str, str], tuple[int, Any]]) -> None:
    """Resolve stable document row IDs without interpreting chemical names."""
    block = _mapping(value, "groups")
    entries.cite(block)
    rows: dict[str, int] = {}

    def fields(item: Mapping[str, Any], allowed: str) -> None:
        if extra := set(item) - set(allowed.split()):
            raise ParameterError(f"unconsumed group fields {sorted(extra)} (group sigma(T) is unsupported)")

    def add(field: str, index: tuple[int, ...], number: Any, unit: str | None = None) -> None:
        if type(number) not in (int, float):
            raise ParameterError(f"group {field} requires a fixed number")
        name = f"group/{field}/{index}"
        entries.add(name, f"group_{field}", index, {"magnitude": number, "unit": unit or "dimensionless"}, name, None)

    def lookup(item: Mapping[str, Any], name: str, ids: Mapping[str, int]) -> int:
        key = _text(item, name, "groups")
        if key not in ids:
            raise ParameterError(f"unknown group {name} {key}")
        return ids[key]

    fields(block, "rows bonds pairs phi site_rows")
    for row in _records(block.get("rows"), "group rows"):
        fields(row, "row_id component_id m sigma_angstrom epsilon_over_k dipole_debye occurrences provenance")
        name = _text(row, "row_id", "groups")
        if name in rows:
            raise ParameterError(f"duplicate group row {name}")
        rows[name] = len(rows)
        ix = (rows[name], lookup(row, "component_id", positions))
        add("m", ix, row.get("m"))
        add("sigma", ix, row.get("sigma_angstrom"), "angstrom")
        add("epsilon", ix, row.get("epsilon_over_k"), "kelvin")
        add("dipole", ix, row.get("dipole_debye", 0), "debye")
        add("occurrences", ix, row.get("occurrences", 1))
    bonds = list(_records(block.get("bonds"), "group bonds"))
    add("bond_count", (), len(bonds))
    for bond in bonds:
        fields(bond, "row_a row_b count provenance")
        add("bond", (lookup(bond, "row_a", rows), lookup(bond, "row_b", rows)), bond.get("count"))
    for pair in _records(block.get("pairs", ()), "group pairs"):
        fields(pair, "row_a row_b k_ij l_ij provenance")
        if pair.get("k_ij") == 0 or pair.get("l_ij") == 0:
            origin = _mapping(pair.get("provenance"), "group pair provenance")
            _text(origin, "source_id", "group pair provenance")
            _text(origin, "locator", "group pair provenance")
        ij = (lookup(pair, "row_a", rows), lookup(pair, "row_b", rows))
        add("k", ij, pair.get("k_ij"))
        add("l", ij, pair.get("l_ij"))
    for component, phi in _mapping(block.get("phi", {}), "group phi").items():
        if component not in positions:
            raise ParameterError(f"unknown group phi component {component}")
        add("phi", (positions[component],), phi)
    for site in _records(block.get("site_rows", ()), "group site_rows"):
        fields(site, "row_id component_id site_id")
        key = (_text(site, "component_id", "groups"), _text(site, "site_id", "groups"))
        if key not in sites:
            raise ParameterError(f"unknown group site {key}")
        add("site", (sites[key][0], lookup(site, "row_id", rows)), 1)


def _charge_graph(document: Mapping[str, Any], entries: _Entries, positions: Mapping[str, int]) -> None:
    """Map physical IDs to ordinals. Native admission owns charge and capacity arithmetic."""
    block = _mapping(document["charge_graph"], "charge_graph")
    entries.cite(block)
    rows = dict(positions)
    if "groups" in document:
        rows = {row["row_id"]: j for j, row in enumerate(document["groups"]["rows"])}

    def fields(record: Mapping[str, Any], keys: str) -> None:
        if extra := set(record) - {"provenance", *keys.split()}:
            raise ParameterError(f"unsupported charge graph fields or finite-k overlap {sorted(extra)}")

    def lookup(record: Mapping[str, Any], key: str, names: Mapping[str, int]) -> int:
        name = _text(record, key, "charge graph")
        if name not in names:
            raise ParameterError(f"unknown charge graph {key} {name}")
        return names[name]

    def add(field: str, ix: tuple[int, ...], number: Any, unit: str | None = None) -> None:
        if type(number) not in (float, int):
            raise ParameterError(f"charge graph {field} requires a fixed number")
        if field in {"numerator", "denominator"} and (type(number) is not int or abs(number) > 2**53):
            raise ParameterError(f"charge_{field} requires an exact integer")
        name = f"charge_graph/{field}/{ix}"
        entries.add(name, f"charge_graph_{field}", ix, {"magnitude": number, "unit": unit or "dimensionless"}, name, None)

    fields(block, "energy polarization self_energy chains")
    for mode in ("polarization", "self_energy"):
        if block.get(mode) != "none":
            raise ParameterError(f"unsupported or overlapping charge graph {mode}")
        add(mode, (), 0)
    add("energy", (), lookup(block, "energy", {"form-factor-only": 0, "charged-hard-chain": 1}))
    for i, chain in enumerate(_records(block.get("chains"), "charge graph chains")):
        fields(chain, "component_id charge_denominator centers links")
        component = lookup(chain, "component_id", positions)
        add("denominator", (i, component), chain.get("charge_denominator"))
        centers: dict[str, int] = {}
        for j, center in enumerate(_records(chain.get("centers"), "charge graph centers")):
            fields(center, "center_id row_id charge_numerator profile")
            name = _text(center, "center_id", "charge graph")
            if name in centers:
                raise ParameterError(f"duplicate charge center {name}")
            centers[name] = j
            ix = (i, j, lookup(center, "row_id", rows))
            add("numerator", ix, center.get("charge_numerator"))
            profile = center.get("profile", "point")
            if profile == "point":
                continue
            profile = _mapping(profile, "charge profile")
            if profile.get("kind") == "point":
                fields(profile, "kind")
            elif profile.get("kind") == "gaussian":
                fields(profile, "kind s")
                add("width", ix, profile.get("s"), "angstrom")
            else:
                raise ParameterError("unknown charge profile")
        for j, link in enumerate(_records(chain.get("links"), "charge graph links")):
            fields(link, "from to length charged_bond")
            if lookup(link, "from", centers) != j or lookup(link, "to", centers) != j + 1:
                raise ParameterError("charge graph links must be consecutive and ordered")
            add("length", (i, j, j + 1), link.get("length"), "angstrom")
            if "charged_bond" in link:
                bond = _mapping(link["charged_bond"], "charged bond")
                fields(bond, "row_a row_b count")
                add("bond", (i, j, lookup(bond, "row_a", rows), lookup(bond, "row_b", rows)), bond.get("count"))


def _association(document: Mapping[str, Any], entries: _Entries, positions: Mapping[str, int],
                 laws: dict[str, tuple[int, Mapping[str, object]]], admission_roles: _Entries
                 ) -> tuple[Mapping[str, Any], dict[tuple[str, str], tuple[int, Any]]]:
    topology = _mapping(document.get("topology", {}), "topology")
    presets = topology.get("presets", ())
    if isinstance(presets, Sequence) and not isinstance(presets, (str, bytes)) and presets:
        raise ParameterError("topology.presets is not supported")
    sites: dict[tuple[str, str], tuple[int, Any]] = {}
    roles: dict[int, int] = {}
    pathways: Mapping[object, int] = {"weighted": 1, "complement": 2}
    for index, item in enumerate(_records(topology.get("sites", ()), "topology.sites")):
        label = f"topology site[{index}]"
        key = (_text(item, "component_id", label), _text(item, "site_id", label))
        if key[0] not in positions:
            continue
        if key in sites:
            raise ParameterError(f"duplicate topology site {key}")
        slot = len(sites)
        sites[key] = (slot, item.get("multiplicity"))
        if "site_role" in item:
            roles[slot] = {"donor": 1, "acceptor": -1}.get(_text(item, "site_role", label), 0)
        entries.cite(_own(item))
        for field, name, value in (
            ("site_pathway", "pathway", pathways.get(item.get("pathway"), 0)),
            ("site_correction", "symmetric_reactive_site_correction", 1),
        ):
            if item.get(name):
                entries.marker(f"topology/{key[0]}/{key[1]}/{name}", field, (slot,), value)
    edges = []
    identities: dict[str, tuple[str, tuple[int, ...]]] = {}
    for index, edge in enumerate(_records(topology.get("edges", ()), "topology.edges")):
        ends = []
        for name in ("endpoint_a", "endpoint_b"):
            endpoint = _mapping(edge.get(name), "topology endpoint")
            label = f"topology edge[{index}].{name}"
            ends.append((_text(endpoint, "component_id", label), _text(endpoint, "site_id", label)))
        if any(component not in positions for component, _ in ends):
            continue
        if missing := next((end for end in ends if end not in sites), None):
            raise ParameterError(f"missing topology site {missing[0]}/{missing[1]}")
        pair = tuple(sites[end][0] for end in ends)
        source = _mapping(edge.get("source"), "topology edge source")
        coefficients = {}
        kind = source.get("kind")
        if "contact_distance" in edge and kind != "ion-pair":
            raise ParameterError("contact_distance requires an ion-pair edge")
        if kind == "ion-pair":
            for field in (*_ASSOCIATION_FIELDS, *_ASSOCIATION_CORRECTIONS, "inputs", "rule_id"):
                if field in edge or field in source:
                    raise ParameterError(f"unconsumed {field} on ion-pair edge")
        elif kind == "explicit":
            for correction in _ASSOCIATION_CORRECTIONS:
                if correction in edge:
                    raise ParameterError(f"unconsumed {correction} on explicit edge {ends[0]}/{ends[1]}")
        if kind in ("explicit", "ion-pair"):
            for name in ("contact_distance",) if kind == "ion-pair" else _ASSOCIATION_FIELDS:
                record = coefficients[name] = _mapping(edge.get(name), f"association {name}")
                if kind == "ion-pair" and "temperature_law" in record:
                    raise ParameterError("ion-pair contact_distance requires a constant value")
                identity = record.get("identity")
                if not isinstance(identity, str):
                    raise ParameterError("association edge identities must be strings")
                if identity in identities and "temperature_law" not in record:
                    raise ParameterError(f"duplicate association identity {identity}")
                identities.setdefault(identity, (name, pair))
        edges.append((pair, edge, source, coefficients))
    recorded_roles: set[int] = set()
    rule_sites: set[int] = set()

    def self_edge(identity: object, name: str) -> tuple[int, ...]:
        if not isinstance(identity, str) or identity not in identities:
            raise ParameterError(f"missing association input {identity}")
        family, index = identities[identity]
        if family != name:
            raise ParameterError(f"association {name} input has wrong family")
        return index

    for pair, edge, source, coefficients in edges:
        kind = source.get("kind")
        if kind in ("explicit", "ion-pair"):
            entries.cite(_own(edge, source))
            for name, record in coefficients.items():
                _scalar(record, _ASSOCIATION_FIELDS.get(name, name), pair, laws, entries)
        elif kind == "combining-rule":
            inputs = _mapping(source.get("inputs"), "combining rule inputs")
            rule = source.get("rule_id")
            induced = rule == "induced-association"
            count = 1 if induced else 2
            resolved = []
            for name in _ASSOCIATION_FIELDS:
                values = inputs.get(name)
                if not isinstance(values, Sequence) or isinstance(values, (str, bytes)) or len(values) != count:
                    raise ParameterError(f"combining rule {rule} requires {count} self edge input(s) in {name}")
                resolved.append([self_edge(value, name) for value in values])
            if resolved[0] != resolved[1]:
                raise ParameterError(f"association inputs disagree for {rule}")
            if induced:
                resolved[0].append(self_edge(inputs.get("volume_source"), "volume"))
            elif "volume_source" in inputs:
                raise ParameterError(f"unconsumed volume_source on {rule}")
            rule_indices = (*pair, *resolved[0][0], *resolved[0][1])
            rule_sites.update(rule_indices)
            entries.marker(rule, "association_combining_rule", rule_indices, 0, declared=_own(edge, source, inputs))
            # Legacy combining-rule records carry no role markers.
            if induced or rule == "geometric-mean-strength" or "energy_correction" in edge:
                for slot in rule_indices:
                    if slot in roles and slot not in recorded_roles:
                        entries.marker(f"topology/site/{slot}/role", "association_site_role", (slot,), roles[slot])
                        recorded_roles.add(slot)
            for correction in _ASSOCIATION_CORRECTIONS:
                if correction in edge:
                    _scalar(_mapping(edge[correction], correction), f"association_{correction}", pair, laws, entries)
        else:
            raise ParameterError(f"unknown association edge source {kind}")
    for slot, role in roles.items():
        if slot in rule_sites and slot not in recorded_roles:
            admission_roles.marker(f"topology/site/{slot}/role", "association_site_role", (slot,), role)
    return topology, sites


_TOPOLOGY_KEYS = ("sites", "edges", "no_cross_association")
_RECORD_KEYS = ("correlations", "pairs")
_FAMILY_FIELDS = {
    **{("permittivity", choice): ("local_field_reduction",) for choice in _LOCAL_FIELD},
    **{("permittivity", choice): ("normalization", "reference_temperature", "reference_pressure")
       for choice in _VOLUME_WEIGHTED_CHOICES},
    ("permittivity", "solvent-mole-weighting"): ("solvents", "normalization"),
}


def _packet_manifest(path: Path) -> dict[str, Any] | None:
    path = path / "packet.toml"
    return tomllib.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def _packet_records(document: Mapping[str, Any]) -> dict[str, Any]:
    topology = document.get("topology", {})
    return {key: document.get(key, ()) for key in _RECORD_KEYS} | {
        key: topology.get(key, ()) for key in _TOPOLOGY_KEYS
    }


def _family_key(record: Mapping[str, Any]) -> dict[str, Any]:
    """Consumed fields of a model_families record, without supplier stamps."""
    kind, choice = record.get("kind"), record.get("choice")
    fields: tuple[str, ...]
    if kind == "electrolyte":
        fields = ("ionic_dispersion", "c_shell", "c_dielectric", "born_work_form") if choice in ("born", "msa-born") else ("ionic_dispersion",)
    else:
        fields = _FAMILY_FIELDS.get((kind, choice), ()) if isinstance(kind, str) and isinstance(choice, str) else ()
    key = {k: sorted(record[k]) if k == "solvents" else _unstamped(record[k]) for k in ("choice", *fields) if k in record}
    if kind == "polar":
        key.setdefault("choice", "none")
        if choice == "dipole-dipole" or "dipole_chain_policy" in record:
            key["dipole_chain_policy"] = record.get("dipole_chain_policy", "cap-mixed-at-two")
    if kind == "permittivity" and choice in _VOLUME_WEIGHTED_CHOICES:
        key.setdefault("normalization", "solvent-normalized")
    if kind == "association" and isinstance(choice, str):
        scale = _association_volume_scale(record, choice)
        if choice == "general-site":
            key["association_volume_scale"] = scale or "sigma-cubed"
    return key


def _named(record: Mapping[str, Any]) -> set[str]:
    """The component ids one component, pair, correlation, site, edge or no-cross record names."""
    ends = [record[key] for key in ("endpoint_a", "endpoint_b") if key in record]
    return {item[key] for item in (record, *ends) for key in ("component_id", "component_id_a", "component_id_b") if key in item}


def _ion_mixing(document: Mapping[str, Any], selected: Sequence[str]) -> list[dict[str, Any]]:
    """Canonical like-sign slots, retaining the document spelling for packet merges."""
    pairs: dict[tuple[str, ...], dict[str, Any]] = {}
    available = {c["component_id"] for c in document.get("components", ())}
    for key in ("cation_mixing", "ion_mixing"):
        legacy = key == "cation_mixing"
        value = document.get(key, [])
        for item in ([value] if isinstance(value, Mapping) else _array(value, key)):
            record = dict(_mapping(item, key))
            expected = {"solvent", "cations", "anion", "coefficients"} if legacy else {
                "solvents", "ions", "counter_ion", "coefficients", "electrostatic_mixing"}
            sparse = not legacy and "kernel" in record
            if sparse:
                expected.remove("counter_ion")
                expected.update(("kernel", "contact", "reference_density"))
                if record["kernel"] not in ("L", "X") or record.get("contact") not in ("unity", "additive"):
                    raise ParameterError("ion_mixing requires kernel L or X and contact unity or additive")
                if record["contact"] == "additive":
                    if record["kernel"] != "X":
                        raise ParameterError("ion_mixing additive contact requires kernel X")
                    expected.add("reference_packing_fraction")
                if record.get("electrostatic_mixing") not in ("none", "local"):
                    raise ParameterError("ion_mixing requires electrostatic_mixing none or local")
            elif not legacy:
                mode = record.get("electrostatic_mixing")
                if mode not in ("none", "unsymmetrical"):
                    raise ParameterError("ion_mixing requires electrostatic_mixing none or unsymmetrical")
                if mode == "unsymmetrical":
                    expected.add("a_phi")
            if set(record) != expected:
                raise ParameterError(f"{key} keys {sorted(record)}; expected {sorted(expected)}")
            solvents = [record["solvent"]] if legacy else list(_array(record["solvents"], "solvents"))
            ions = list(_array(record["cations" if legacy else "ions"], "ions"))
            coefficients = list(_records(record["coefficients"], "cation_mixing coefficient"))
            if sparse:
                counters = []
                for coefficient in coefficients:
                    if _field(coefficient, "cation_mixing") == "cation_triple_mixing":
                        counters.append(_text(coefficient, "counter_ion", "ion_mixing triple"))
                if len(coefficients) != len(counters) + 1:
                    raise ParameterError("ion_mixing requires exactly one pair coefficient")
            else:
                counters = [record["anion" if legacy else "counter_ion"]]
                if len(coefficients) != 2:
                    raise ParameterError(f"{key} needs solvents, two ions, one counter-ion and two coefficients")
            names = [*solvents, *ions, *counters]
            if not solvents or len(ions) != 2:
                raise ParameterError(f"{key} needs solvents and two ions")
            if any(not isinstance(n, str) or n not in available for n in names) or len(set(names)) != len(names):
                raise ParameterError(f"{key} participants must be distinct known components: {names}")
            pair = tuple(sorted(ions))
            if pair in pairs:
                raise ParameterError(f"duplicate {key} pair")
            record["cations" if legacy else "ions"] = list(pair)
            if not legacy:
                record["solvents"] = sorted(solvents)
            pairs[pair] = dict(key=key, record=record, solvents=sorted(solvents), ions=list(pair), counters=sorted(counters))
    chosen = [pairs[pair] for pair in sorted(pairs) if set(pair) <= set(selected)]
    if any(not {*r["solvents"], *r["counters"]} <= set(selected) for r in chosen):
        raise ParameterError("ion_mixing selection omits its solvent or counter-ion")
    return chosen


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
                       l_ij: Mapping[tuple[str, str], float] | None = None,
                       local_field_cross_odd: Mapping[tuple[str, str], float] | None = None) -> dict[str, object]:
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
    local_field_cross_odd : mapping of ordered component pairs to float, optional
        Dimensionless D1m odd coefficient in the supplied pair orientation.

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
        choices/coefficients conflict, ion mixing is incompletely selected,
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
    merged: dict[str, Any] = dict(
        schema="epcsaft.parameters", schema_version=1, components=[], correlations=[], pairs=[],
        model_coefficients=None, materialization=[], topology={key: [] for key in _TOPOLOGY_KEYS},
    )
    families: dict[str, tuple[str, Mapping[str, Any]]] = {}
    mixing_pairs: dict[tuple[str, ...], dict[str, Any]] = {}
    absent = {kind: {"kind": kind, "choice": "none"} for kind in _FAMILY_DEFAULTS}
    documents = []
    all_selected = [name for _, names in packets for name in names]
    selected = set()
    for packet, names in packets:
        path = Path(root) / packet / "parameters" / "parameters.json"
        document = json.loads(path.read_text(encoding="utf-8"))
        if document.get("schema") != "epcsaft.parameters" or document.get("schema_version") != 1 or set(document) - _KEYS:
            raise _core.ParameterError(f"{packet} is not a schema 1 parameter document the Engine reads")
        if "transport" in document or "influence" in document:
            raise ParameterError("EOS-bound property rows require their complete document via Parameters.from_mapping")
        if "groups" in document:
            raise ParameterError("grouped packets require the complete document via Parameters.from_mapping")
        chosen = set(names)
        if "charge_graph" in document:
            if chosen != {c["component_id"] for c in document["components"]}:
                raise ParameterError("charge graph packets require a complete component selection")
            graph = _mapping(document["charge_graph"], "charge_graph")
            settings = {key: value for key, value in graph.items() if key != "chains"}
            combined = merged.setdefault("charge_graph", {**settings, "chains": []})
            if settings != {key: value for key, value in combined.items() if key != "chains"}:
                raise ParameterError("conflicting charge graph declarations")
            chains = list(_records(graph.get("chains"), "charge graph chains"))
            if not chains:
                raise ParameterError("charge graph requires at least one chain")
            combined["chains"].extend(chains)  # native ordinals are assigned after the component merge
        for mixing in _ion_mixing(document, all_selected):
            key, record = mixing["key"], mixing["record"]
            if not {*mixing["solvents"], *mixing["ions"], *mixing["counters"]} <= chosen:
                raise ParameterError(f"{key} must come from one complete source selection")
            existing = mixing_pairs.setdefault(tuple(mixing["ions"]), record)
            if existing != record:
                raise ParameterError(f"conflicting {key} declarations")
            if existing is record:
                merged.setdefault(key, []).append(record)
        if missing := sorted(chosen - {c["component_id"] for c in document["components"]}):
            raise _core.ParameterError(
                f"{packet} has no component {missing[0]}; see components[].component_id in {path}"
            )
        selected |= chosen  # a component taken twice is refused by from_mapping as a duplicate component_id
        _canonical_pairs(document)
        declared = _family_records(document)
        for kind in absent:
            family_record = declared.get(kind, absent[kind])
            first, kept = families.setdefault(kind, (packet, family_record))
            this, that = _family_key(family_record), _family_key(kept)
            if this == that and kept is absent[kind]:
                families[kind] = (packet, family_record)  # an omitted family never displaces a declared one
            if this == that or (kind == "association" and family_record["choice"] == "none"):
                continue
            # A component without sites joins general-site exactly; every other difference is refused.
            if kind != "association" or kept["choice"] != "none":
                raise _core.ParameterError(f"{kind} model {this} in {packet} conflicts with {that} in {first}")
            families[kind] = (packet, family_record)
        coefficients = document.get("model_coefficients", [])
        if merged["model_coefficients"] is not None and _unstamped(merged["model_coefficients"]) != _unstamped(coefficients):
            raise _core.ParameterError(f"model_coefficients of {packet} differ from those of {packets[0][0]}")
        if merged["model_coefficients"] is None:
            merged["model_coefficients"] = coefficients
        retained = [c for name in names for c in document["components"] if c["component_id"] == name]
        if retained and _has_born_solvent_declaration(iter(document["components"])) and not _has_born_solvent_declaration(iter(retained)):
            retained[0].setdefault("fixed", {})["born_solvent"] = {"value": {"magnitude": 0, "unit": "dimensionless"}}
        merged["components"] += retained
        declared_ids = {c["component_id"] for c in document["components"]}
        for pair in document.get("pairs", ()):
            a, b = pair.get("component_id_a"), pair.get("component_id_b")
            if a not in declared_ids or b not in declared_ids:
                for item in pair.get("coefficients", ()):
                    if isinstance(item, Mapping) and (fam := item.get("family")) in {
                        "ion_solvent_suppression_coefficient", "k_ij_qq", "k_ij_mu_q", *_LOCAL_PAIRS
                    }:
                        raise _core.ParameterError(f"{fam} on unknown pair {a}/{b}")
        for key, records in _packet_records(document).items():
            store = merged if key in _RECORD_KEYS else merged["topology"]
            store[key].extend(record for record in records if _named(record) <= chosen)
        manifest = _packet_manifest(path.parent.parent)
        manifest_domains = manifest["domains"] if manifest is not None else ()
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
    seen_odd: set[tuple[str, str]] = set()
    for family, values in (("k_ij", k_ij or {}), ("l_ij", l_ij or {}), ("local_field_cross_odd", local_field_cross_odd or {})):
        for (a, b), magnitude in values.items():
            if a == b or not {a, b} <= selected:
                raise _core.ParameterError(f"{family} pair ({a}, {b}) needs two selected components")
            if family == "local_field_cross_odd":
                if a > b:
                    a, b, magnitude = b, a, -magnitude
                if (a, b) in seen_odd:
                    raise ParameterError(f"duplicate {family} override for {a}/{b}")
                seen_odd.add((a, b))
                if not magnitude:
                    magnitude = 0.
            matches = [p for p in merged["pairs"] if {p["component_id_a"], p["component_id_b"]} == {a, b}]
            if family == "local_field_cross_odd":
                matches = [p for p in matches if any(c["family"] == family for c in p["coefficients"])]
                if len(matches) != 1 or sum(c["family"] == family for c in matches[0]["coefficients"]) != 1:
                    raise ParameterError(f"override requires one declared {family} for {a}/{b}")
            if not matches:
                pair = {"component_id_a": a, "component_id_b": b, "coefficients": []}
                merged["pairs"].append(pair)
                matches = [pair]
            # A set k_ij replaces the pair's k_ij temperature law and reciprocal-temperature slope across all matching records.
            replaced = {"k_ij", "k_ij_reciprocal_temperature_slope"} if family == "k_ij" else {family}
            old: list[dict[str, Any]] = []
            for match in matches:
                retained_coeffs: list[dict[str, Any]] = []
                for c in match["coefficients"]:
                    if c["family"] in replaced:
                        old.append(c)
                    else:
                        retained_coeffs.append(c)
                match["coefficients"] = retained_coeffs
            matches[0]["coefficients"].append({
                "identity": next((c["identity"] for c in old if c["family"] == family), f"pair/{a}/{b}/{family}"),
                "family": family, "value": {"magnitude": magnitude, "unit": "dimensionless"},
                "provenance": {"locator": "caller-declared"}})
            merged["pairs"] = [p for p in merged["pairs"] if p["coefficients"]]
    if any(r.get("choice") in _LOCAL_FIELD for r in merged["model_families"]) and any(
        _neutral_local_selection(doc, selected) for _, doc, _ in documents
    ) and not any(c["fixed"]["charge_number"]["value"]["magnitude"] for c in merged["components"]):
        merged["model_families"] = [dict(kind="electrolyte", choice="none") if r["kind"] == "electrolyte" else r
                                    for r in merged["model_families"]]
        merged["model_coefficients"] = [c for c in merged["model_coefficients"] if c["family"] != "born_shell_dielectric_fraction"]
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
        self.component_ids, self.site_ids = component_ids, site_ids
        self._bounds: _core.DomainBounds | None = None
        self._document: _core.ParameterDocument | None = None
        self._document_refusal: str | None = None  # why a fit has no document
        self._source: tuple[Mapping[str, object], list[list[Any]], list[tuple[int, Any, str]]] | None = None
        self._packet_selection: tuple[Path, tuple[tuple[str, tuple[str, ...]], ...]] | None = None

    @property
    def packet_selection(self) -> tuple[Path, tuple[tuple[str, tuple[str, ...]], ...]] | None:
        """Return the packet root and ordered version/component selection, if recorded."""
        return self._packet_selection

    @property
    def eos_fingerprint(self) -> str:
        """Ordered EOS identity for binding optional transport and influence rows."""
        return _record_document(self).eos_fingerprint()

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
                     l_ij: Mapping[tuple[str, str], float] | None = None,
                     local_field_cross_odd: Mapping[tuple[str, str], float] | None = None) -> Parameters:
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
        local_field_cross_odd : mapping of ordered component pairs to float, optional
            Dimensionless D1m odd coefficient in the supplied pair orientation.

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
        parameters = cls.from_mapping(parameter_document(directory, selection, k_ij=k_ij, l_ij=l_ij,
                                                         local_field_cross_odd=local_field_cross_odd))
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
        component_records = {}
        for index, record in enumerate(_records(document.get("components"), "components")):
            name = _text(record, "component_id", f"components[{index}]")
            if name in component_records:
                raise ParameterError(f"duplicate component_id {name}")
            component_records[name] = record
        selected_ids = tuple(component_records if components is None else components)
        for index, name in enumerate(selected_ids):
            if not isinstance(name, str) or not name:
                raise ParameterError(f"component selection[{index}] must be a non-empty string")
        positions = {name: index for index, name in enumerate(selected_ids)}
        if len(positions) != len(selected_ids):
            raise ParameterError("duplicate selected component")
        if missing := next((name for name in selected_ids if name not in component_records), None):
            raise ParameterError(f"unknown component_id {missing}")

        _canonical_pairs(document)
        entries = _Entries()
        laws: dict[str, tuple[int, Mapping[str, object]]] = {}
        for mixing in _ion_mixing(document, selected_ids):
            record = mixing["record"]
            first, *others = mixing["solvents"]
            sparse = "kernel" in record
            ion_indices = [positions[name] for name in mixing["ions"]]
            if not sparse:
                ion_indices.append(positions[mixing["counters"][0]])
            mixing_indices = [positions[first], *ion_indices]
            if sparse:
                for field, value in (("ion_mixing_kernel", 1 if record["kernel"] == "L" else 2),
                                     ("ion_mixing_contact", int(record["contact"] == "additive")),
                                     ("ion_mixing_electrostatic", int(record["electrostatic_mixing"] == "local"))):
                    entries.marker(field, field, mixing_indices, value)
                for name, field in (("reference_density", "ion_mixing_reference_density"),
                                    ("reference_packing_fraction", "ion_mixing_reference_packing")):
                    if name in record:
                        scale = _mapping(record[name], name)
                        if set(scale) != {"magnitude", "unit"}:
                            raise ParameterError(f"{name} needs exactly magnitude and unit")
                        entries.add(field, field, mixing_indices, scale, name, scale)
                for solvent in others:
                    field = "ion_mixing_additional_solvent"
                    entries.marker(field, field, [positions[solvent], *ion_indices], 1)
            elif mixing["key"] == "ion_mixing":
                asymmetric = record["electrostatic_mixing"] == "unsymmetrical"
                entries.marker("ion_mixing", "ion_mixing", mixing_indices, int(asymmetric))
                for solvent in others:
                    entries.marker("ion_mixing_solvent", "ion_mixing_solvent", [positions[solvent], *ion_indices], 1)
                if asymmetric:
                    slope = _mapping(record["a_phi"], "ion_mixing a_phi")
                    solvent_name = _text(slope, "reference_solvent", "a_phi")
                    if solvent_name not in positions:
                        raise ParameterError("a_phi reference_solvent must be a selected component")
                    _scalar(slope, "mixing_a_phi", [positions[solvent_name], *ion_indices], laws, entries)
            for item in _records(record["coefficients"], "cation_mixing coefficient"):
                field = _field(item, "cation_mixing")
                triple = sparse and field == "cation_triple_mixing"
                expected = {"identity", "family", "value"} | ({"counter_ion"} if triple else set())
                if set(item) != expected:
                    raise ParameterError(f"cation_mixing coefficient keys {sorted(item)}; expected {sorted(expected)}")
                if set(_mapping(item["value"], "cation_mixing value")) != {"magnitude", "unit"}:
                    raise ParameterError(f"cation_mixing coefficient {item['identity']} value needs exactly magnitude and unit")
                slots = [*mixing_indices, positions[item["counter_ion"]]] if triple else mixing_indices
                if sparse:
                    field = "ion_triple_mixing" if triple else "ion_pair_mixing"
                entries.coefficient(item, field, slots, name="cation_mixing")
        for name, position in positions.items():
            prefix = f"component/{name}"
            record = component_records[name]
            fixed = _mapping(record.get("fixed", {}), f"{prefix}/fixed")
            if "local_field_orientation_law" in fixed:
                _selector(entries, "local_field_orientation_law", f"{prefix}/local_field_orientation_law", (position,),
                          fixed["local_field_orientation_law"], ("none", "iapws-r8-97", "log-reduced-density"))
            for field in ("molar_mass", "charge_number", "charged_molecule_ion", "born_solvent"):
                if field in fixed:
                    identity = f"{prefix}/{field}"
                    entries.coefficient(_mapping(fixed[field], identity), field, (position,), name=identity, identity=identity)
            for item in _records(record.get("coefficients", ()), f"{prefix}/coefficients"):
                field = _field(item, "component")
                if not isinstance(item.get("identity"), str):
                    raise ParameterError(f"{prefix}/coefficients has no identity")
                entries.coefficient(item, field, (position,))
        if selected_ids and _has_born_solvent_declaration(iter(component_records.values())) and not any(e.field == "born_solvent" for e in entries):
            entries.marker(f"component/{selected_ids[0]}/born_solvent", "born_solvent", (0,), 0)
        _correlations(document, entries, positions)
        for index, pair in enumerate(_records(document.get("pairs", ()), "pair")):
            a, b = (_text(pair, key, f"pair[{index}]") for key in ("component_id_a", "component_id_b"))
            coefficients = _records(pair.get("coefficients", ()), f"pair/{a}/{b} coefficients")
            if a not in positions or b not in positions:
                if a not in component_records or b not in component_records:
                    for item in coefficients:
                        fam = item.get("family")
                        if fam in _LOCAL_PAIRS or fam in {"ion_solvent_suppression_coefficient", "k_ij_qq", "k_ij_mu_q"}:
                            raise ParameterError(f"{fam} on unknown pair {a}/{b}")
                continue
            indices = (positions[a], positions[b])
            for item in coefficients:
                field = _field(item, "pair")
                pair_identity = item.get("identity")
                if not isinstance(pair_identity, str):
                    raise ParameterError(f"pair/{a}/{b} coefficient has no identity")
                if field == "k_ij_reciprocal_temperature_slope":
                    entries.coefficient(item, field, indices)
                    if "reference_temperature" not in item:
                        raise ParameterError(f"missing reference temperature for {pair_identity}")
                    reference = _mapping(item["reference_temperature"], "pair reference temperature")
                    entries.add(f"{pair_identity}/reference_temperature", "k_ij_reference_temperature", indices, reference, pair_identity, reference)
                else:
                    _scalar(item, field, indices, laws, entries)
        choices = _model_families(document, entries, positions, component_records)
        admission_roles = _Entries()
        topology, sites = _association(document, entries, positions, laws, admission_roles)
        if "groups" in document:
            if set(positions) != set(component_records):
                raise ParameterError("grouped models require the complete component selection")
            _groups(document["groups"], entries, positions, sites)
        if "charge_graph" in document:
            if set(positions) != set(component_records):
                raise ParameterError("charge graph requires the complete component selection")
            _charge_graph(document, entries, positions)
        declared: set[frozenset[str]] = set()
        for index, item in enumerate(_records(topology.get("no_cross_association", ()), "no_cross_association")):
            a, b = str(item.get("component_id_a")), str(item.get("component_id_b"))
            label = f"no_cross_association[{index}]"
            if unknown := {a, b} - set(component_records):
                raise ParameterError(f"{label}: unknown components {sorted(unknown)}")
            if a == b:
                raise ParameterError(f"{label}: {a} paired with itself")
            pair_key = frozenset((a, b))
            if pair_key in declared:
                raise ParameterError(f"{label}: {a}/{b} declared twice")
            if "provenance" not in item:
                raise ParameterError(f"{label}: {a}/{b} has no provenance")
            declared.add(pair_key)
            if a in positions and b in positions:
                entries.marker(f"no_cross_association/{a}/{b}", "no_cross_association", (positions[a], positions[b]), 0, declared=_own(item))

        if "pathway_weight" in document:
            weight = _mapping(document["pathway_weight"], "pathway_weight")
            loading = _mapping(weight.get("loading"), "pathway_weight.loading")
            ends = [positions.get(cast(str, loading.get(end)), -1) for end in ("numerator", "denominator")]
            if -1 in ends:
                raise ParameterError("pathway_weight loading needs two selected components")
            entries.marker("pathway_weight/loading", "pathway_loading", ends, 0, declared=_own(weight, loading))
            for item in _records(weight.get("coefficients", ()), "pathway_weight coefficients"):
                term = tuple(_FIELDS["pathway_weight"]).index(_field(item, "pathway_weight"))
                entries.coefficient(item, "pathway_weight", (term,), name="pathway_weight")

        native_document = _set_fields(
            _core.ParameterDocument(),
            component_ids=list(selected_ids), site_ids=[f"{component}/{site}" for component, site in sites],
            site_component=[positions[component] for component, _ in sites],
            site_multiplicity=[multiplicity for _, multiplicity in sites.values()],
            entries=[*entries, *admission_roles] if admission_roles else entries, **choices,
        )
        if "transport" in document or "influence" in document:
            native_document.entries = entries
            fingerprint = native_document.eos_fingerprint()
            source = (fingerprint if tuple(component_records) == selected_ids
                      else cls.from_mapping(document).eos_fingerprint)
            _property_entries(document, positions, entries, fingerprint, source)
            if admission_roles:
                check = _core.ParameterDocument(native_document)
                check.entries = [*native_document.entries, *admission_roles]
                _core.build_parameters(check)
            native_document.entries = entries
        result = cls(_core.build_parameters(native_document), selected_ids, tuple(sites))
        if admission_roles:
            # Check declared roles in native admission while preserving legacy parameter records.
            native_document.entries = entries
        bounds = []
        own_domains = cast(list[Any], document.get("domains", []))
        own_ids = {d["domain_id"] for d in own_domains}
        own_document_wide = own_ids - {source["domain_id"] for source in _sources(document)} if own_ids else set()
        for kind in ("transport", "influence"):
            own_document_wide.difference_update(r["domain"] for r in _records(document.get(kind, ()), kind))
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
                for field, quantity in _DOMAIN_QUANTITIES.items():
                    fraction, intensive = field == "ion_mole_fraction", field in ("temperature", "pressure")
                    if intensive:
                        if not (cited or (chosen and domain_id in document_wide)):
                            continue
                    elif not chosen or (not fraction and domain.get("solvent") not in selected_ids):
                        continue
                    default_unit = "dimensionless" if fraction else domain.get(f"{field}_unit", "")
                    for suffix, limit in (("min", _core.DomainLimit.Minimum), ("max", _core.DomainLimit.Maximum)):
                        if (key := f"{field}_{suffix}") not in domain:
                            continue
                        values = domain[key] if field == "solute_molality" else {"": domain[key]}
                        for solute, value in values.items():
                            names = [] if intensive else [solute] if solute else domain.get("ionic_strength_solutes", [])
                            bound_indices = [positions[n] for n in names if n in chosen]
                            if not intensive and not fraction and not bound_indices:
                                continue
                            magnitude, unit = (value["magnitude"], value["unit"]) if isinstance(value, Mapping) else (value, default_unit)
                            if intensive:
                                if (bound := (packet, domain_id, key, magnitude, unit)) in intensive_bounds:
                                    continue
                                intensive_bounds.add(bound)
                            solvent = 0 if intensive or fraction else positions[domain["solvent"]]
                            bounds.append(_core.DomainBound(packet, domain_id, solute, unit, quantity, limit, solvent, bound_indices, magnitude))
        if bounds or choices["permittivity_choice"] in _LOCAL_FIELD:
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
    eos_changed = False
    for entry, declarations in zip(parameters._document.entries, values, strict=True):
        if float(declarations[0]["magnitude"]).hex() == entry.magnitude.hex():
            continue
        eos_changed |= not entry.field.startswith(("transport.", "influence."))
        for value in declarations:
            value["magnitude"] = entry.magnitude
            if value["unit"] != entry.unit:
                value["unit"] = entry.unit
    for index, record, key in scalars:
        record[key] = values[index][0]["magnitude"]
    if eos_changed and ("transport" in document or "influence" in document):
        base = {k: v for k, v in document.items() if k not in ("transport", "influence")}
        fingerprint = Parameters.from_mapping(base).eos_fingerprint
        for kind in ("transport", "influence"):
            for row in cast(list[dict[str, Any]], document.get(kind, ())):
                row.setdefault("origin_eos_fingerprint", row["eos_fingerprint"])
                row["eos_fingerprint"] = fingerprint
    return document


def _record_document(parameters: Parameters) -> _core.ParameterDocument:
    """Return the retained document an ASL record serializes, or raise why there is none."""
    if parameters._document is None:
        raise ValueError(f"ASL record: {parameters._document_refusal or 'parameters built without a parameter document'}")
    return parameters._document
