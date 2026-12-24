"""Declare number distributions and explicit, neutral PC-SAFT chains.

Masses, median and repeat mass share one declared unit. Node fractions
are conditional on the polymer. Association site counts in the polymer
template are per repeat. Native rounding resolves half ties upward.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Literal, NamedTuple

from . import _core
from .parameters import Parameters, _Entries, _record_document


class Single(NamedTuple):
    """One monodisperse molar mass in the caller's declared mass unit."""

    mass: float


class SchulzZimm(NamedTuple):
    """Continuous Schulz–Zimm (gamma) number distribution.

    ``mn`` is the number-average molar mass in the caller's mass unit.
    ``dispersity`` is ``D = M_w / M_n > 1``, with shape ``k = 1 / (D - 1)``.
    Set ``nodes`` >= 1. With one node only ``sum_x`` and ``mn`` match
    the analytic moments, since ``mw = mz = mn``.
    """

    mn: float
    dispersity: float
    nodes: int


class SchulzFlory(NamedTuple):
    """Continuous Schulz–Flory number distribution with k = 1 and D = 2.

    Supply number-average molar mass ``mn`` in the caller's mass unit and
    ``nodes`` >= 1. Quadrature rejects the discrete geometric law requested
    through ``GeometricSchulzFlory``.
    """

    mn: float
    nodes: int


class GeometricSchulzFlory(NamedTuple):
    """Request the unsupported discrete law explicitly."""


class LogNormal(NamedTuple):
    """Log-normal distribution with ``nodes`` >= 1 and log-space standard deviation ``sigma``.

    ``median`` is M_0 in the caller's mass unit for the specified ``form``.
    The mean log mass under the number measure is ``mu_N = ln M_0`` for
    ``"number"`` and ``mu_N = ln M_0 - sigma^2`` for ``"weight"``.
    """

    median: float
    form: Literal["number", "weight"]
    sigma: float
    nodes: int


class Wesslau(NamedTuple):
    """Weight-measure log-normal distribution with ``nodes`` >= 1.

    ``median`` is the weight median M_0 in the caller's mass unit. The width
    ``beta`` gives ``sigma^2 = beta^2 / 2`` (Chee 1985, Eqs. 38–40) and
    ``mu_N = ln M_0 - sigma^2`` under the number measure. The averages are
    ``M_n = M_0 exp(-beta^2 / 4)`` and ``M_w = M_0 exp(+beta^2 / 4)``.
    """

    median: float
    beta: float
    nodes: int


Distribution = Single | SchulzZimm | SchulzFlory | GeometricSchulzFlory | LogNormal | Wesslau


class Moments(NamedTuple):
    """Moments of the discrete node distribution.

    ``sum_x`` is the dimensionless sum of node number fractions. ``mn``,
    ``mw`` and ``mz`` are the number-, weight- and z-average molar masses
    in the caller's declared mass unit.
    """

    sum_x: float
    mn: float
    mw: float
    mz: float


class Spectrum(NamedTuple):
    """Diagnostics for the dimensionless Jacobi matrix J, using Frobenius norms.

    ``relative_residual`` is the dimensionless eigenpair residual
    ``||J V - V Lambda|| / ||J||`` (zero for zero J). ``orthogonality`` is
    the dimensionless eigenvector error ``||V^T V - I||``. ``min_gap`` is
    the minimum spacing of adjacent dimensionless eigenvalues, or ``None``
    for one node. ``smallest_mass`` is the smallest node mass and
    ``mass_error`` its error scale propagated from the eigenpair residual,
    both in the caller's declared mass unit. ``tail_sensitivity`` measures
    dimensionless tail-weight sensitivity (zero for one node).
    """

    relative_residual: float
    orthogonality: float
    min_gap: float | None
    smallest_mass: float
    mass_error: float
    tail_sensitivity: float


class NumberDistribution(NamedTuple):
    """Discrete polymer distribution and its ``moments``.

    ``masses`` are molar masses in the caller's declared mass unit. ``x`` and
    ``w`` are dimensionless number and weight fractions conditional on the
    polymer. ``spectrum`` gives eigensolve diagnostics, or ``None`` for
    ``Single`` and for support formed by rounding and merging nodes.
    """

    masses: list[float]
    x: list[float]
    w: list[float]
    moments: Moments
    spectrum: Spectrum | None


class PolymerExpansion(NamedTuple):
    """Expanded ``document`` for ``Parameters.from_mapping`` and both distributions.

    ``original`` is the number distribution before repeat rounding and merging.
    ``nodes`` is the resulting number distribution used in the document.
    """

    document: dict[str, Any]
    original: NumberDistribution
    nodes: NumberDistribution


def _support(result: _core._PolymerSupport) -> NumberDistribution:
    masses, x, w, moments, spectrum = result
    return NumberDistribution(masses, x, w, Moments(*moments), None if spectrum is None else Spectrum(*spectrum))


def quadrature(distribution: Distribution) -> NumberDistribution:
    """Return number-measure nodes in the input mass unit and conditional fractions."""
    return _support(_core.polymer_quadrature(type(distribution).__name__, distribution._asdict()))


def build_polymer(template: Parameters, parent: str, distribution: Distribution, *,
                  mass_unit: Literal["g/mol", "kg/mol"],
                  segments_per_mass: tuple[float, str] | None = None,
                  repeat_mass: float | None = None) -> PolymerExpansion:
    """Replace the template parent's mass and segment count at each node.

    Supply ``segments_per_mass`` as m/M in mol/g or mol/kg. Use ``mass_unit``
    (g/mol or kg/mol) for the distribution and ``repeat_mass``. Associating
    parents require a repeat mass and per-repeat site counts. Repeat counts
    round half ties upward and equal counts merge into one node.

    Check ``Mixture.outside_domains`` on the template before expansion.
    The mapping for ``Parameters.from_mapping`` carries neither template
    packet validity bounds nor citations. Those bounds therefore cannot
    trigger ``DomainWarning`` on the expanded mixture.
    """
    d, original, nodes = _core.build_polymer(
        _record_document(template), parent, mass_unit, segments_per_mass, repeat_mass,
        type(distribution).__name__, distribution._asdict(),
    )
    return PolymerExpansion(_mapping(d), _support(original), _support(nodes))


def build_copolymer(parent: str, molar_mass_kg_per_mol: float, m: float, *,
                    rows: Sequence[tuple[str, float, float, float]],
                    bonds: Sequence[tuple[str, str, float]],
                    associating_row: str | None = None,
                    sites: Sequence[tuple[str, int]] = (),
                    edges: Sequence[tuple[str, str, float, float]] = ()) -> dict[str, Any]:
    """Build one grouped parent for Parameters.from_mapping.

    Supply molar mass in kg/mol and dimensionless segment count ``m``.
    Only ``associating_row`` may carry sites. A chain with m = 1 has no bonds.
    Rows give ID, segment fraction, diameter in Å and energy over k in K.
    Bonds give two row IDs in declaration order and the unordered pair
    fraction. Sites give ID and multiplicity. Explicit edges give two
    site IDs, energy over k in K and dimensionless association volume.
    """
    d = _core.ParameterDocument()
    d.component_ids = [parent]
    d.base_choice = "pc-saft"
    d.association_choice = "general-site" if sites else "none"
    d.electrolyte_choice = d.permittivity_choice = d.polar_choice = "none"
    d.site_ids = [f"{parent}/{name}" for name, _ in sites]
    d.site_component = [0 for _ in sites]
    d.site_multiplicity = [count for _, count in sites]
    indices = {name: i for i, (name, _) in enumerate(sites)}
    if len(indices) != len(sites) or "" in indices:
        raise _core.ParameterError("invalid or duplicate site ID")
    entries = _Entries()

    def add(field: str, ix: list[int], magnitude: float, unit: str) -> None:
        entries.add(f"{field}/{ix}", field, ix, {"magnitude": magnitude, "unit": unit}, field, None)

    add("molar_mass", [0], molar_mass_kg_per_mol, "kilogram / mole")
    add("charge_number", [0], 0, "elementary-charge")
    for a, b, energy, volume in edges:
        if a not in indices or b not in indices:
            raise _core.ParameterError("unknown site ID")
        ix = [indices[a], indices[b]]
        add("association_energy_over_k", ix, energy, "kelvin")
        add("association_volume", ix, volume, "dimensionless")
    d.entries = entries
    result, ids = _core.build_copolymer(d, m, rows, bonds, associating_row)
    return _mapping(result, ids)


def _mapping(d: _core.ParameterDocument, row_ids: Sequence[str] = ()) -> dict[str, Any]:
    """Restore schema names for the explicit records materialized by Rust."""
    ids = d.component_ids
    components: list[dict[str, Any]] = [{"component_id": name, "fixed": {}, "coefficients": []} for name in ids]
    families = {name: {"kind": name, "choice": getattr(d, f"{name}_choice")}
                for name in ("base", "association", "electrolyte", "permittivity", "polar")}
    if d.association_volume_scale is not None:
        families["association"]["association_volume_scale"] = d.association_volume_scale
    if d.dipole_chain_policy is not None:
        families["polar"]["dipole_chain_policy"] = d.dipole_chain_policy
    endpoints = [{"component_id": ids[c], "site_id": name.removeprefix(f"{ids[c]}/")}
                 for c, name in zip(d.site_component, d.site_ids, strict=True)]
    sites = [dict(end, multiplicity=n) for end, n in zip(endpoints, d.site_multiplicity, strict=True)]
    pairs: dict[tuple[int, ...], dict[str, Any]] = {}
    edges: dict[tuple[int, ...], dict[str, Any]] = {}
    markers = []
    rows: list[dict[str, Any]] = [{"row_id": name, "component_id": ids[0]} for name in row_ids]
    bonds, site_rows = [], []
    entries = d.entries
    references = {tuple(e.index): {"magnitude": e.magnitude, "unit": e.unit}
                  for e in entries if e.field == "k_ij_reference_temperature"}
    for e in entries:
        field, ix = e.field, tuple(e.index)
        value = {"magnitude": e.magnitude, "unit": e.unit}
        record: dict[str, Any] = {"identity": e.identity, "value": value}
        if field in ("group_bond_count", "k_ij_reference_temperature"):
            continue
        if field == "group_bond":
            bonds.append({"row_a": row_ids[ix[0]], "row_b": row_ids[ix[1]], "count": e.magnitude})
        elif field == "group_site":
            site_rows.append(dict(endpoints[ix[0]], row_id=row_ids[ix[1]]))
        elif field.startswith("group_"):
            name = field.removeprefix("group_")
            key = {"sigma": "sigma_angstrom", "epsilon": "epsilon_over_k", "dipole": "dipole_debye"}.get(name, name)
            rows[ix[0]][key] = e.magnitude
        elif field in ("molar_mass", "charge_number"):
            components[ix[0]]["fixed"][field] = record
        elif len(ix) == 1:
            record["family"] = "segment_diameter" if field == "sigma_constant" else field
            components[ix[0]]["coefficients"].append(record)
        elif field.startswith("association_"):
            edge = edges.setdefault(ix, {"endpoint_a": endpoints[ix[0]], "endpoint_b": endpoints[ix[1]],
                                         "source": {"kind": "explicit"}})
            edge[field.removeprefix("association_")] = record
        else:
            ends = {"component_id_a": ids[ix[0]], "component_id_b": ids[ix[1]]}
            if field == "no_cross_association":
                markers.append(dict(ends, provenance={"source_id": e.identity}))
                continue
            if field == "k_ij_reciprocal_temperature_slope":
                record["reference_temperature"] = references[ix]
            record["family"] = field
            pairs.setdefault(ix, dict(ends, coefficients=[]))["coefficients"].append(record)
    result = {"schema": "epcsaft.parameters", "schema_version": 1, "components": components,
              "model_families": list(families.values()), "pairs": list(pairs.values()),
              "topology": {"sites": sites, "edges": list(edges.values()), "no_cross_association": markers}}
    if rows:
        result["groups"] = {"rows": rows, "bonds": bonds, "site_rows": site_rows}
    return result
