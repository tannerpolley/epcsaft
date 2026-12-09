"""Shared schema-1 record construction and loss checks for PC-SAFT exchange."""

from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from itertools import combinations
from math import isfinite
from typing import Any

from epcsaft import Parameters

Record = dict[str, Any]


@dataclass(frozen=True)
class RejectedRow:
    locator: str
    endpoints: tuple[tuple[str, ...], ...]
    reason: str
    distinct: bool = False

    def applies_to(self, *groups: set[str]) -> bool:
        if not self.endpoints or not groups:
            return False
        if self.distinct and len(self.endpoints) == 2:
            return any(
                i != j and bool(groups[i].intersection(self.endpoints[0]))
                and bool(groups[j].intersection(self.endpoints[1]))
                for i in range(len(groups)) for j in range(len(groups))
            )
        selected = set().union(*groups)
        return all(selected.intersection(names) for names in self.endpoints)


@dataclass(frozen=True)
class ExchangeResult:
    """Source records and refusals. Use select to admit a model from a partial import."""

    parameters: Record | None
    rejected: tuple[RejectedRow, ...]

    def select(self, components: Sequence[str]) -> Parameters:
        """Admit a named selection only if no rejected row applies to it."""
        aliases = {
            component["component_id"]: set(component["identifier"].get("aliases", ()))
            for component in (self.parameters["components"] if self.parameters is not None else ())
        }
        groups = [{cid, *aliases.get(cid, ())} for cid in dict.fromkeys(components)]
        for row in self.rejected:
            if row.applies_to(*groups):
                raise ValueError(f"{row.locator}: {row.reason}")
        if self.parameters is None:
            raise ValueError("no admitted parameter records")
        return Parameters.from_mapping(self.parameters, components=components)


@contextmanager
def account(rejected: list[RejectedRow], locator: str,
            endpoints: tuple[tuple[str, ...], ...], *, distinct: bool = False) -> Iterator[None]:
    try:
        yield
    except (ValueError, ArithmeticError) as error:
        rejected.append(RejectedRow(locator, endpoints, str(error), distinct=distinct))


def require_keys(record: Record, allowed: str, location: str) -> None:
    if unknown := set(record).difference(allowed.split()):
        raise ValueError(f"{location}: unsupported fields {', '.join(sorted(unknown))}")


def number(value: object, field: str) -> float:
    try:
        if isinstance(value, bool) or value is None:
            raise ValueError
        result = float(str(value))
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"{field}: expected a finite number") from error
    if not isfinite(result):
        raise ValueError(f"{field}: expected a finite number")
    return result


def document(source: str, components: list[Record], pairs: list[Record],
             sites: list[Record], edges: list[Record], *, polar: str = "none",
             at_temperature: float | None = None, unresolved: set[frozenset[str]] | None = None) -> Record:
    connected = {
        frozenset((edge["endpoint_a"]["component_id"], edge["endpoint_b"]["component_id"]))
        for edge in edges
    }
    site_components = dict.fromkeys(site["component_id"] for site in sites)
    domain: Record = {"domain_id": source, "kind": "source-parametrization"}
    if at_temperature is not None:
        domain.update(temperature_min=at_temperature, temperature_max=at_temperature, temperature_unit="kelvin")
    result = {
        "schema": "epcsaft.parameters", "schema_version": 1,
        "document_id": source, "document_version": 1, "purpose": "external-document",
        "sources": [{"source_id": source, "citation": source, "use_basis": "caller-provided exchange input"}],
        "domains": [domain],
        "components": components, "pairs": pairs,
        "correlations": [], "model_coefficients": [],
        "model_families": [
            {"family_id": f"model/{kind}", "kind": kind, "choice": choice}
            for kind, choice in (
                ("base", "pc-saft"), ("association", "general-site" if sites else "none"),
                ("electrolyte", "none"), ("permittivity", "none"), ("polar", polar)
            )
        ],
        "topology": {
            "sites": sites, "edges": edges,
            "no_cross_association": [
                {"component_id_a": a, "component_id_b": b,
                 "provenance": provenance(source, "source association policy has no edge between this pair")}
                for a, b in combinations(site_components, 2)
                if frozenset((a, b)) not in connected and frozenset((a, b)) not in (unresolved or ())
            ],
        },
    }
    if not unresolved:
        Parameters.from_mapping(result)
    return result


def provenance(source: str, locator: str) -> Record:
    return {"source_id": source, "locator": locator, "domain_id": source}


def coefficient(prefix: str, family: str, magnitude: float, unit: str, prov: Record) -> Record:
    return {"identity": f"{prefix}/{family}", "family": family,
            "value": {"magnitude": magnitude, "unit": unit}, "provenance": prov}


def pair(a: str, b: str, k: float, size_correction: float, prov: Record) -> Record:
    return {
        "component_id_a": a, "component_id_b": b,
        "coefficients": [
            coefficient(f"pair/{a}/{b}", family, magnitude, "dimensionless", prov)
            for family, magnitude in (("k_ij", k), ("l_ij", size_correction))
        ],
    }


def scalar(record: Record, unit: str) -> float:
    if "temperature_law" in record:
        raise ValueError("temperature-dependent parameters cannot be exported")
    require_keys(record, "value provenance identity family", "coefficient")
    value = record["value"]
    require_keys(value, "unit magnitude", "quantity")
    if value["unit"] != unit:
        raise ValueError(f"unsupported export unit {value['unit']!r}, expected {unit!r}")
    return number(value["magnitude"], "magnitude")


def positive_association(energy: float, volume: float) -> None:
    if not (isfinite(energy) and isfinite(volume) and min(energy, volume) > 0):
        raise ValueError("explicit association energy and volume must be positive")


def exchange_parameters(params: Record, *, polar: set[str]) -> None:
    """Refuse native terms outside the constant neutral PC-SAFT exchange profile."""
    Parameters.from_mapping(params)
    if params.get("correlations") or params.get("model_coefficients"):
        raise ValueError("correlations and model coefficients cannot be exported")
    choices = {"base": {"pc-saft"}, "association": {"general-site", "none"},
               "electrolyte": {"none"}, "permittivity": {"none"}, "polar": polar}
    for family in params["model_families"]:
        require_keys(family, "family_id kind choice provenance", "model family")
        if family["choice"] not in choices.get(family["kind"], set()):
            raise ValueError(f"unsupported model choice {family['kind']}/{family['choice']}")
    require_keys(params["topology"], "sites edges no_cross_association presets", "topology")
    for site in params["topology"]["sites"]:
        require_keys(site, "component_id site_id site_role multiplicity provenance", "site")
    for component in params["components"]:
        require_keys(component, "component_id identifier fixed coefficients provenance", "component")
        require_keys(component["fixed"], "molar_mass charge_number", "fixed parameters")
        if scalar(component["fixed"]["charge_number"], "elementary-charge"):
            raise ValueError("charged species cannot be exported")


def pair_values(row: Record) -> tuple[float, float]:
    require_keys(row, "component_id_a component_id_b coefficients provenance", "pair")
    values = {c["family"]: scalar(c, "dimensionless") for c in row["coefficients"]}
    require_keys(values, "k_ij l_ij", "pair coefficients")
    return values["k_ij"], values.get("l_ij", 0.0)
