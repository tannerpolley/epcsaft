"""Read pinned IUPAC ThermoML DataReport XML for native regression.

Admits measured pure liquid–vapor pressure and binary VLE with a measured
liquid mole fraction. Accounting is per NumValues row in archive order.
The file and SHA-256 stay with the ledger; no download or weighting is implicit.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from math import isfinite
from pathlib import Path
from typing import Literal
from xml.etree import ElementTree as ET

from epcsaft import Parameters, regression
from epcsaft.equilibrium import Amounts, Free, Phase, Pinned, Problem

NAMESPACE = "http://www.iupac.org/namespaces/ThermoML"
MappingKind = Literal["temperature", "pressure", "mole_fraction"]
_ROLE = {"Liquid": "liquid", "Gas": "vapor"}
_FIELDS: dict[str, tuple[MappingKind, str, str, int]] = {
    "Temperature, K": ("temperature", "K", "K", 1),
    "Pressure, kPa": ("pressure", "kPa", "Pa", 1000),
    "Vapor or sublimation pressure, kPa": ("pressure", "kPa", "Pa", 1000),
    "Mole fraction": ("mole_fraction", "1", "1", 1),
}


@dataclass(frozen=True)
class Quantity:
    role: str
    index: str
    label: str
    original_value: str
    original_unit: str
    si_value: float
    si_unit: str
    phase: tuple[str, ...]
    compound_id: str | None
    basis: str | None
    method: str | None
    uncertainty: tuple[Uncertainty, ...]


@dataclass(frozen=True)
class Uncertainty:
    kind: str
    assessment: str | None
    original_value: str
    si_value: float
    confidence_percent: str | None
    coverage_factor: str | None


def _fixed_pressure_error(pressure: Quantity) -> ValueError:
    return ValueError(
        f"fixed-pressure binary VLE at {pressure.original_value} {pressure.original_unit} "
        "with specified liquid composition is unsupported by the native bubble-point observation"
    )


@dataclass(frozen=True)
class Component:
    compound_id: str
    sample_id: str | None
    names: tuple[str, ...]
    cas_number: str | None


@dataclass(frozen=True)
class ObservationRow:
    doi: str
    series: str
    point: int
    components: tuple[Component, ...]
    quantities: tuple[Quantity, ...]
    temperature: Quantity
    pressure: Quantity | None
    liquid: tuple[Quantity, ...]
    vapor: tuple[Quantity, ...]

    def native_observations(
        self, parameters: Parameters, components: Mapping[str, str], *,
        vapor_scale: float = 1.0,
    ) -> tuple[regression.Observation, ...]:
        """Declare native measurements using explicit ThermoML-to-Engine identities.

        Pressure uses log ratio. The caller supplies a difference scale for
        vapor composition if desired. Source uncertainty never sets fit weights.
        """
        names = tuple(components[c.compound_id] for c in self.components)
        if len(set(names)) != len(names) or set(names) != set(parameters.component_ids):
            raise ValueError("ThermoML component mapping must match the selected native components")
        if len(names) == 1:
            assert self.pressure is not None
            return (regression.saturation_pressure_observation(
                parameters, component=names[0], T=self.temperature.si_value,
                observed=self.pressure.si_value, form="log_ratio",
            ),)
        if self.pressure is not None and self.pressure.role == "constraint":
            raise _fixed_pressure_error(self.pressure)
        x: dict[str, float] = {}
        for quantity in self.liquid:
            assert quantity.compound_id is not None
            x[components[quantity.compound_id]] = quantity.si_value
        if len(x) == 1:  # Binary closure on the explicitly declared mole-fraction basis.
            name = next(iter(x))
            other = next(item for item in names if item != name)
            x[other] = 1.0 - x[name]
        problem = Problem(T=self.temperature.si_value, P=Free(self.pressure.si_value if self.pressure else None),
                          feed=Amounts(x), phases=[Phase("L", kind="liquid"),
                                                   Phase("V", kind="vapor", amount=Pinned(0.0))])
        items = []
        if self.pressure is not None:
            items.append(regression.observation(parameters, "pressure", problem, observed=self.pressure.si_value,
                                                form="log_ratio"))
        for quantity in self.vapor:
            assert quantity.compound_id is not None
            items.append(regression.observation(parameters, "mole_fraction", problem, observed=quantity.si_value,
                                                phase="V", species=[components[quantity.compound_id]],
                                                form="difference", scale=vapor_scale))
        return tuple(items)


@dataclass(frozen=True)
class AccountingRow:
    doi: str | None
    series: str
    series_ordinal: int
    point: int
    rejection: str | None
    source_values_xml: str


@dataclass(frozen=True)
class ThermoMLReport:
    sha256: str
    source: str
    version: tuple[str | None, str | None]
    observations: tuple[ObservationRow, ...]
    ledger: tuple[AccountingRow, ...]


def _component_id(node: ET.Element) -> str | None:
    return node.findtext("nCompIndex") or node.findtext("RegNum/nOrgNum") or node.findtext("RegNum/nCASRNum")


def _indexed(nodes: list[ET.Element], key: str) -> dict[str, ET.Element]:
    found = {}
    for node in nodes:
        index = node.findtext(key)
        if index is None:
            raise ValueError(f"missing {key}")
        if index in found:
            raise ValueError(f"duplicate {key}={index}")
        found[index] = node
    return found


def _value(text: str | None, factor: int, what: str) -> float:
    try:
        if text is None:
            raise ValueError
        value = float(Decimal(text) * factor)
    except (InvalidOperation, ValueError, OverflowError) as error:
        raise ValueError(f"invalid or absent {what}: {text!r}") from error
    if not isfinite(value):
        raise ValueError(f"nonfinite {what}: {text!r}")
    return value


def _uncertainty(definition: ET.Element, value: ET.Element, factor: int) -> tuple[Uncertainty, ...]:
    records = []
    for tag in ("PropUncertainty", "VarUncertainty", "ConstrUncertainty", "CombinedUncertainty"):
        combined = tag == "CombinedUncertainty"
        prefix = "Comb" if combined else ""
        key = f"n{prefix}UncertAssessNum"
        assessments = _indexed(definition.findall(tag), key) if tag != "ConstrUncertainty" else {}
        for node in value.findall(tag):
            assessment = node.findtext(key)
            if assessment is None and tag != "ConstrUncertainty":
                raise ValueError(f"{tag}: missing {key}")
            metadata = assessments.get(assessment) if assessment is not None else node
            if metadata is None:
                raise ValueError(f"{tag}: unknown uncertainty assessment {assessment}")
            confidence = metadata.findtext(f"n{prefix}UncertLevOfConfid")
            coverage = metadata.findtext(f"n{prefix}CoverageFactor")
            for code, kind in (("Std", "standard"), ("Expand", "expanded")):
                entries = [(node.findtext(f"n{prefix}{code}UncertValue"), kind)]
                asym = node.find(f"Asym{prefix}{code}Uncert")
                if asym is not None:
                    entries.extend((asym.findtext(f"n{side}Value"), f"{kind}-{side.lower()}")
                                   for side in ("Positive", "Negative"))
                for original, descriptor in entries:
                    if original is not None:
                        records.append(Uncertainty(f"combined-{descriptor}" if combined else descriptor,
                                                   assessment, original, _value(original, factor, tag),
                                                   confidence, coverage))
    return tuple(records)


def _quantity(definition: ET.Element, value: ET.Element, role: str, index: str) -> Quantity:
    if role == "property":
        owner = definition.find("Property-MethodID")
        group = definition.find("Property-MethodID/PropertyGroup/*")
        name = group.findtext("ePropName") if group is not None else None
        method = ((group.findtext("eMethodName") or group.findtext("sMethodName"))
                  if group is not None else None)
        if (group is None or group.find("Prediction") is not None or group.find("CriticalEvaluation") is not None
                or method is None or method.lower().startswith(("predict", "calculat", "extrapolat"))):
            raise ValueError(f"property {index}: no measured method ({method!r})")
        if definition.findtext("ePresentation") != "Direct value, X":
            raise ValueError(f"property {index}: unsupported presentation")
        phase_path, original = "PropPhaseID/ePropPhase", value.findtext("nPropValue")
    else:
        prefix = "Var" if role == "variable" else "Constraint"
        owner = definition.find("VariableID" if role == "variable" else "ConstraintID")
        name = owner.findtext("VariableType/*" if role == "variable" else "ConstraintType/*") if owner is not None else None
        method = None
        phase_path, original = f"{prefix}PhaseID/e{prefix}Phase", value.findtext(f"n{prefix}Value")
    if name is None or name not in _FIELDS:
        raise ValueError(f"{role} {index}: unsupported observable or composition basis {name!r}")
    kind, source_unit, si_unit, factor = _FIELDS[name]
    si = _value(original, factor, f"{role} {index} {name}")
    assert original is not None
    if (kind == "mole_fraction" and not 0 <= si <= 1) or (kind != "mole_fraction" and si <= 0):
        raise ValueError(f"{role} {index}: out-of-range {name} value {original}")
    phases = tuple((item.text or "") for item in definition.findall(phase_path))
    return Quantity(role, index, name, original, source_unit, si, si_unit, phases,
                    _component_id(owner) if owner is not None else None,
                    "mole-fraction" if kind == "mole_fraction" else None,
                    method, _uncertainty(definition, value, factor))


def _read_point(doi: str, series: str, ordinal: int, point: ET.Element,
                definition: ET.Element, compounds: Mapping[str, ET.Element]) -> ObservationRow:
    components = []
    for node in definition.findall("Component"):
        cid = _component_id(node)
        if cid is None or cid not in compounds:
            raise ValueError(f"unknown series compound ID {cid!r}")
        compound = compounds[cid]
        sample = node.findtext("nSampleNm")
        if sample is not None and sample not in {n.findtext("nSampleNm") for n in compound.findall("Sample")}:
            raise ValueError(f"unknown sample ID {sample!r} for compound {cid}")
        components.append(Component(cid, sample, tuple(n.text or "" for n in compound.findall("sCommonName")),
                                    compound.findtext("RegNum/nCASRNum")))
    ids = {component.compound_id for component in components}
    if len(components) not in (1, 2) or len(ids) != len(components):
        raise ValueError("only distinct pure or binary VLE compounds are supported")
    phases = [n.text for n in definition.findall("PhaseID/ePhase")]
    if Counter(phases) != Counter(_ROLE.keys()):
        raise ValueError(f"unsupported VLE phases {phases!r}")
    quantities: list[Quantity] = []
    for role, tag, key in (("variable", "Variable", "nVarNumber"), ("property", "Property", "nPropNumber")):
        definitions = _indexed(definition.findall(tag), key)
        values = _indexed(point.findall(f"{tag}Value"), key)
        if unknown := values.keys() - definitions.keys():
            raise ValueError(f"unknown {key}={','.join(sorted(unknown))}")
        if missing := definitions.keys() - values.keys():
            raise ValueError(f"missing {key}={','.join(sorted(missing))}")
        quantities.extend(_quantity(definitions[index], value, role, index) for index, value in values.items())
    for i, node in enumerate(definition.findall("Constraint"), start=1):
        quantities.append(_quantity(node, node, "constraint", node.findtext("nConstraintNumber") or str(i)))
    temperature = [item for item in quantities if _FIELDS[item.label][0] == "temperature"]
    pressure = [item for item in quantities if _FIELDS[item.label][0] == "pressure"]
    if len(temperature) != 1 or len(pressure) > 1:
        raise ValueError("ambiguous or missing temperature/pressure conditions")
    if any(set(item.phase) - _ROLE.keys() for item in quantities):
        raise ValueError("quantity refers to an unsupported phase")
    x: list[Quantity] = []
    y: list[Quantity] = []
    for quantity in quantities:
        if quantity.basis is None:
            continue
        if quantity.compound_id not in ids or quantity.phase not in (("Liquid",), ("Gas",)):
            raise ValueError(f"{quantity.role} {quantity.index}: composition lacks a resolvable phase or compound")
        (x if quantity.phase == ("Liquid",) else y).append(quantity)
    for composition in (x, y):
        if len({item.compound_id for item in composition}) != len(composition):
            raise ValueError("duplicate composition for the same phase and compound")
        if len(composition) == 2 and sum(Decimal(item.original_value) for item in composition) != 1:
            raise ValueError("binary mole fractions do not sum to one")
    if len(ids) == 1:
        if not pressure or pressure[0].label != "Vapor or sublimation pressure, kPa" or pressure[0].role != "property" or x or y:
            raise ValueError("expected one measured pure liquid–vapor pressure")
    elif pressure and pressure[0].role == "constraint":
        raise _fixed_pressure_error(pressure[0])
    elif (not x or (not y and not pressure)
          or any(item.role != "property" for item in y)):
        raise ValueError("binary VLE requires liquid composition and observed pressure or vapor composition")
    return ObservationRow(doi, series, ordinal, tuple(components), tuple(quantities), temperature[0],
                          pressure[0] if pressure else None, tuple(x), tuple(y))


def read_thermoml(path: Path, *, expected_sha256: str) -> ThermoMLReport:
    """Verify exact bytes before parsing a caller-provided ThermoML archive file."""
    payload = path.read_bytes()
    digest = sha256(payload).hexdigest()
    if digest != expected_sha256:
        raise ValueError(f"{path}: ThermoML SHA-256 mismatch")
    # ThermoML has no DTD. Reject declarations before parsing any entities.
    if b"<!DOCTYPE" in payload.upper() or b"<!ENTITY" in payload.upper() or b"\x00" in payload:
        raise ValueError("ThermoML XML must be ASCII-compatible and contain no DTD or entities")
    root = ET.fromstring(payload)
    prefix = f"{{{NAMESPACE}}}"
    if root.tag != f"{prefix}DataReport":
        raise ValueError("expected IUPAC ThermoML DataReport namespace")
    for node in root.iter():
        if node.tag.startswith(prefix):
            node.tag = node.tag.removeprefix(prefix)
    doi = root.findtext("Citation/sDOI")
    version = root.findtext("Version/nVersionMajor"), root.findtext("Version/nVersionMinor")
    compounds = {}
    for node in root.findall("Compound"):
        if (cid := _component_id(node)) is None or cid in compounds:
            raise ValueError(f"missing or duplicate ThermoML compound ID {cid}")
        compounds[cid] = node
    observations = []
    ledger = []
    definitions = root.findall("PureOrMixtureData")
    series_counts = Counter(node.findtext("nPureOrMixtureDataNumber") for node in definitions)
    for series_ordinal, definition in enumerate(definitions, 1):
        series = definition.findtext("nPureOrMixtureDataNumber")
        series_id = series if series is not None else f"ordinal-{series_ordinal}"
        seen: set[tuple[tuple[str, str, float], ...]] = set()
        for ordinal, point in enumerate(definition.findall("NumValues"), 1):
            rejection = None
            try:
                if not doi:
                    raise ValueError("missing published DOI")
                if series is not None and series_counts[series] > 1:
                    raise ValueError(f"duplicate series ID {series}")
                row = _read_point(doi, series_id, ordinal, point, definition, compounds)
                key = tuple(sorted((item.role, item.index, item.si_value) for item in row.quantities))
                if key in seen:
                    raise ValueError("duplicate numeric point in series")
                seen.add(key)
                observations.append(row)
            except ValueError as error:
                rejection = str(error)
            ledger.append(AccountingRow(doi, series_id, series_ordinal, ordinal, rejection,
                                        ET.tostring(point, encoding="unicode")))
    for series_ordinal, definition in enumerate(root.findall("ReactionData"), 1):
        series_id = definition.findtext("nReactionDataNumber") or f"reaction-{series_ordinal}"
        for ordinal, point in enumerate(definition.findall("NumValues"), 1):
            ledger.append(AccountingRow(doi, series_id, series_ordinal, ordinal, "unsupported reaction observation",
                                        ET.tostring(point, encoding="unicode")))
    return ThermoMLReport(digest, str(path), version, tuple(observations), tuple(ledger))
