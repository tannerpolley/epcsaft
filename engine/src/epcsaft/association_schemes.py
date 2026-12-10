"""Expand named association schemes into explicit parameter-document topology."""

from collections.abc import Mapping, Sequence
from copy import deepcopy
from sys import float_info

from ._core import ParameterError


def scheme(
    component_id: str,
    name: str,
    *,
    energy_over_k: float,
    volume: float,
    identity_prefix: str,
    provenance: Mapping[str, object] | Sequence[Mapping[str, object]],
    minority: str | None = None,
) -> dict[str, list[dict[str, object]]]:
    """Return the sites and self-association edge for a single component.

    The supported Huang–Radosz schemes are 1A (one self-bonding site),
    2B (one donor and one acceptor), 3B (two sites of one role and one of
    the other), and 4C (two of each). For 3B, specify the role with one
    site as ``minority="donor"`` or ``minority="acceptor"``.

    Supply finite, nonnegative ``energy_over_k`` in kelvin and dimensionless
    ``volume``. The two coefficient identities append ``/energy_over_k`` and
    ``/volume`` to ``identity_prefix``. The supplied provenance cites the sites
    and the edge source.

    Merge the returned ``sites`` and ``edges`` lists into the document's
    ``topology`` with the ``general-site`` association family. Declare
    cross-component interactions separately.
    """
    if name not in ("1A", "2B", "3B", "4C"):
        raise ParameterError(f"unknown association scheme {name!r}")
    if name == "3B":
        if minority not in ("donor", "acceptor"):
            raise ParameterError("3B requires minority='donor' or minority='acceptor'")
    elif minority is not None:
        raise ParameterError("minority is only supported for 3B")

    for field, identifier in (("component_id", component_id), ("identity_prefix", identity_prefix)):
        if not isinstance(identifier, str) or not identifier.strip():
            raise ParameterError(f"{field} must be a non-empty string")
    for field, value in (("energy_over_k", energy_over_k), ("volume", volume)):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 <= value <= float_info.max:
            raise ParameterError(f"{field} must be finite and nonnegative")

    if isinstance(provenance, Mapping) and provenance:
        citation: dict[str, object] | list[dict[str, object]] = dict(provenance)
    elif isinstance(provenance, Sequence) and provenance and all(
        isinstance(record, Mapping) and record for record in provenance
    ):
        citation = [dict(record) for record in provenance]
    else:
        raise ParameterError("provenance must be a non-empty citation or sequence of citations")

    if name == "1A":
        sites = [("a", "self", 1)]
    else:
        donor_count = 2 if name == "4C" or minority == "acceptor" else 1
        acceptor_count = 2 if name == "4C" or minority == "donor" else 1
        sites = [("a", "donor", donor_count), ("b", "acceptor", acceptor_count)]
    return {
        "sites": [
            {"component_id": component_id, "site_id": site, "site_role": role,
             "multiplicity": count, "provenance": deepcopy(citation)}
            for site, role, count in sites
        ],
        "edges": [{
            "endpoint_a": {"component_id": component_id, "site_id": "a"},
            "endpoint_b": {"component_id": component_id, "site_id": sites[-1][0]},
            "source": {"kind": "explicit", "provenance": deepcopy(citation)},
            "energy_over_k": {"identity": f"{identity_prefix}/energy_over_k",
                              "value": {"magnitude": energy_over_k, "unit": "kelvin"}},
            "volume": {"identity": f"{identity_prefix}/volume",
                       "value": {"magnitude": volume, "unit": "dimensionless"}},
        }],
    }
