"""Synthetic declarations through both native admission and the public mapping."""
from typing import Any

import pytest

from epcsaft import ParameterError, Parameters, _core, polymers as p
from epcsaft.parameters import document_mapping


def template() -> Parameters:
    def coefficient(name: str, value: float, unit: str) -> dict[str, Any]:
        return {"family": name, "identity": name, "value": {"magnitude": value, "unit": unit}}

    return Parameters.from_mapping({
        "schema": "epcsaft.parameters", "schema_version": 1,
        "components": [{"component_id": "P", "fixed": {
            "charge_number": coefficient("charge_number", 0, "elementary-charge"),
            "molar_mass": coefficient("molar_mass", 10, "gram / mole")},
            "coefficients": [coefficient("segment_count", 1, "dimensionless"),
                             coefficient("segment_diameter", 3.8, "angstrom"),
                             coefficient("dispersion_energy_over_k", 200, "kelvin")]}],
        "model_families": [{"kind": "base", "choice": "pc-saft"},
                           {"kind": "association", "choice": "general-site"},
                           {"kind": "electrolyte", "choice": "none"},
                           {"kind": "permittivity", "choice": "none"}],
        "topology": {"sites": [{"component_id": "P", "site_id": name, "multiplicity": 1} for name in ("A", "B")],
                     "edges": [{"endpoint_a": {"component_id": "P", "site_id": "A"},
                                "endpoint_b": {"component_id": "P", "site_id": "B"},
                                "source": {"kind": "explicit"},
                                "energy_over_k": coefficient("energy", 2000, "kelvin"),
                                "volume": coefficient("volume", 0.02, "dimensionless")}]},
    })


def round_trip(document: dict[str, Any]) -> Parameters:
    params = Parameters.from_mapping(document)
    again = Parameters.from_mapping(document_mapping(params))
    assert again.eos_fingerprint == params.eos_fingerprint
    return params


def test_number_quadrature_and_rounding() -> None:
    law = p.SchulzFlory(22, 2)
    q = p.quadrature(law)
    assert q.moments == pytest.approx((1, 22, 44, 66))
    assert q == p.quadrature(p.SchulzZimm(22, 2, 2))
    assert q.spectrum is not None and q.spectrum.relative_residual < 1e-13
    result = p.build_polymer(template(), "P", law, mass_unit="g/mol", segments_per_mass=(0.1, "mol/g"), repeat_mass=10)
    assert result.original == q
    assert result.nodes.masses == [10, 80]
    assert result.nodes.moments.mw == pytest.approx(50.4963, abs=5e-5)
    d = result.document
    assert round_trip(d).component_ids == ("P__p0", "P__p1")
    assert [site["multiplicity"] for site in d["topology"]["sites"]] == [1, 8, 1, 8]
    assert len(d["topology"]["edges"]) == 4
    assert [c["fixed"]["molar_mass"]["value"]["magnitude"] for c in d["components"]] == [0.01, 0.08]
    assert [item["value"]["magnitude"] for c in d["components"] for item in c["coefficients"]
            if item["family"] == "segment_count"] == [1, 8]
    si = p.build_polymer(template(), "P", p.Single(0.08), mass_unit="kg/mol",
                         segments_per_mass=(100, "mol/kg"), repeat_mass=0.01)
    assert si.document["components"][0]["coefficients"][0]["value"]["magnitude"] == 8


def test_log_normal_measure_and_wesslau() -> None:
    assert p.quadrature(p.LogNormal(100, "number", 0.5, 16)).moments.mn == pytest.approx(113.3148453)
    assert p.quadrature(p.LogNormal(100, "weight", 0.5, 16)).moments.mn == pytest.approx(88.2496903)
    assert p.quadrature(p.Wesslau(100, 1, 16)).moments.mn == pytest.approx(77.8800783)


def test_polymer_refusals() -> None:
    with pytest.raises(ParameterError, match="geometric"):
        p.quadrature(p.GeometricSchulzFlory())
    with pytest.raises(ParameterError, match="form"):
        _core.polymer_quadrature("LogNormal", {"median": 1, "sigma": 1, "nodes": 2})
    with pytest.raises(ParameterError, match="dispersity"):
        p.quadrature(p.SchulzZimm(100, 1, 2))
    with pytest.raises(ParameterError, match="missing m/M"):
        p.build_polymer(template(), "P", p.Single(10), mass_unit="g/mol", repeat_mass=10)
    with pytest.raises(ParameterError, match="incompatible"):
        p.build_polymer(template(), "P", p.Single(10), mass_unit="g/mol", segments_per_mass=(1, "K"), repeat_mass=10)


def test_grouped_fractional_bonds_and_site_owner() -> None:
    rows = [("A", 0.5, 3.3, 180.0), ("B", 0.5, 4.3, 230.0)]
    d = p.build_copolymer("P", 1, 10, rows=rows, bonds=[("A", "A", 0.25), ("A", "B", 0.5), ("B", "B", 0.25)],
                          associating_row="B", sites=[("H", 1), ("O", 2)], edges=[("H", "O", 2000, 0.02)])
    assert round_trip(d).component_ids == ("P",)
    assert [row["m"] for row in d["groups"]["rows"]] == [5, 5]
    assert [bond["count"] for bond in d["groups"]["bonds"]] == [2.25, 4.5, 2.25]
    assert [site["row_id"] for site in d["groups"]["site_rows"]] == ["B", "B"]
    with pytest.raises(ParameterError, match="reversed"):
        p.build_copolymer("P", 1, 10, rows=rows, bonds=[("B", "A", 1)])
    with pytest.raises(ParameterError, match="sum to one"):
        p.build_copolymer("P", 1, 10, rows=rows, bonds=[("A", "B", 0.5)])
