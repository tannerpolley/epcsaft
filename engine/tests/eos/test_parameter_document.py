"""Parameter document assembly, admission and declared model choices."""
import json
import math
import subprocess
import sys
import warnings
from collections.abc import Iterator, Sequence
from copy import deepcopy
from pathlib import Path
from typing import Any

import pytest

from epcsaft import DomainWarning, Mixture, ParameterError, Parameters, Pure, _core
from epcsaft import association_schemes
from epcsaft import equilibrium as eq
from epcsaft.eos import ActiveParameter, DensityActionDirection, ParameterActionDirection, ParameterFamily
from epcsaft.parameters import document_mapping, parameter_document
from tests.equilibrium import test_cross_association_declarations as cross_association
from tests.eos import test_pathway_weight as pathway_weight
from tests.native_inputs import mea_mapping
from tests.packets import PACKETS, packet_path, parameters_json


def test_utf8_packet_readers_under_c_locale(tmp_path: Path) -> None:
    thermo = PACKETS / "zhang-2011-mea-ideal-gas-cp/1/parameters/ideal-gas-cp-polynomial-records.json"
    thermo_path = tmp_path / thermo.name
    thermo_path.write_text(thermo.read_text(encoding="utf-8").replace("monoethanolamine", "méa"), encoding="utf-8")
    # Isolate LC_CTYPE from the test runner and disable Python's UTF-8 mode so the locale determines default decoding.
    script = r"""
import locale
import sys
from pathlib import Path

from epcsaft import Parameters, ThermochemistryPacket
from epcsaft.parameters import document_mapping, parameter_document

root = Path(sys.argv[1])
prior = locale.setlocale(locale.LC_CTYPE)
try:
    locale.setlocale(locale.LC_CTYPE, "C")
    methane = parameter_document(root, [("gross-2001-methane-ethane/4", ["methane"])])
    assert "97\u2013300 kelvin" in str(methane["materialization"][0]["domains"])
    polar = "gross-vrabec-2006/1"
    merged = parameter_document(root, [(polar, ["acetone"])])
    loaded = Parameters.from_json(root / polar / "parameters" / "parameters.json", components=["acetone"])
    for document in (merged, document_mapping(loaded)):
        assert "Acetone row, sigma (\u00c5) column" in str(document["components"])
    assert ThermochemistryPacket(sys.argv[2]).species_ids == ("m\u00e9a",)
finally:
    locale.setlocale(locale.LC_CTYPE, prior)
"""
    run = subprocess.run([sys.executable, "-X", "utf8=0", "-c", script, str(PACKETS), str(thermo_path)],
                         capture_output=True, encoding="utf-8", check=False)
    assert run.returncode == 0, run.stderr


def native(parameters: Parameters) -> tuple[Any, ...]:
    """Everything build_parameters reads: components, sites, choices and every entry in order."""
    d: Any = parameters._document
    return (tuple(d.component_ids), tuple(d.site_component), tuple(d.site_multiplicity), d.base_choice,
            d.association_choice, d.association_volume_scale, d.electrolyte_choice, d.ionic_dispersion_choice, d.permittivity_choice,
            d.polar_choice, tuple((e.identity, e.field, tuple(e.index), e.magnitude, e.unit) for e in d.entries))


def test_held_correction_from_packet_edge_records() -> None:
    path = parameters_json("sodium-acetate-butanol-reacting-lle", 1)
    packet = json.loads(path.read_text(encoding="utf-8"))
    components = ("water", "1-butanol")
    frozen = Mixture(Parameters.from_mapping(packet, components=components))
    def endpoints(edge: dict[str, Any]) -> tuple[str, str]:
        return edge["endpoint_a"]["component_id"], edge["endpoint_b"]["component_id"]
    selected = [e for e in packet["topology"]["edges"] if set(endpoints(e)) <= set(components)]
    self_edges = {a: e for e in selected for a, b in [endpoints(e)] if a == b}
    for edge in selected:
        a, b = endpoints(edge)
        if a == b:
            continue
        edge["source"] = {"kind": "combining-rule", "rule_id": "wolbach-sandler", "inputs": {
            name: [self_edges[c][name]["identity"] for c in (a, b)] for name in ("energy_over_k", "volume")
        }}
        del edge["energy_over_k"], edge["volume"]
        edge["energy_correction"] = {"identity": "Held2014/Eq17", "value": cross_association.value(0.026, "dimensionless")}
    parameters = Parameters.from_mapping(packet, components=components)
    assert list(parameters._native.temperature_law_coefficient_identities).count("Held2014/Eq17") == 1
    corrected = Mixture(parameters)
    for t in (273.15, 298.15, 323.15):
        actual = corrected.state(t, rho=100.0, x=(0.4, 0.6)).pressure
        reference = frozen.state(t, rho=100.0, x=(0.4, 0.6)).pressure
        matches = actual == pytest.approx(reference, rel=1e-12, abs=0)
        assert matches == (t == 298.15)


def test_induced_association_resolves_partner_and_volume_source() -> None:
    doc = cross_association.document(rule=True)
    edges = doc["topology"]["edges"]
    removed = edges.pop(0)  # Only water provides a self edge.
    for edge in edges[1:]:
        edge["source"] = {"kind": "combining-rule", "rule_id": "induced-association", "inputs": {
            "energy_over_k": ["water/energy"], "volume": ["water/volume"], "volume_source": "water/volume",
        }}
    parameters = Parameters.from_mapping(doc)
    assert [row[2] for row in native(parameters)[-1] if row[1] == "association_combining_rule"] == [
        (0, 3, 2, 3, 2, 3), (2, 1, 2, 3, 2, 3),
    ]
    invalid = deepcopy(doc)
    invalid["topology"]["edges"][1]["source"]["inputs"]["volume_source"] = "water/energy"
    with pytest.raises(ParameterError, match="volume input has wrong family"):
        Parameters.from_mapping(invalid)
    edges.append(removed)
    with pytest.raises(ParameterError, match="already has a self edge"):
        Parameters.from_mapping(doc)


@pytest.mark.parametrize(("kind", "message"), [("explicit", "unconsumed energy_correction"),
                                               ("geometric-mean-strength", "corrections are incompatible")])
def test_energy_correction_refusals(kind: str, message: str) -> None:
    doc = cross_association.document(rule=True)
    edge = doc["topology"]["edges"][0 if kind == "explicit" else 2]
    if kind != "explicit":
        edge["source"]["rule_id"] = kind
    edge["energy_correction"] = {"identity": "correction", "value": cross_association.value(0.026, "dimensionless")}
    with pytest.raises(ParameterError, match=message):
        Parameters.from_mapping(doc)


def test_geometric_association_refuses_alias_and_same_role_self_edge() -> None:
    doc = cross_association.document(rule=True)
    edges, sites = (doc["topology"][name] for name in ("edges", "sites"))
    edges[2]["source"]["rule_id"] = "Elliott"
    with pytest.raises(ParameterError, match="unknown association rule Elliott"):
        Parameters.from_mapping(doc)
    edges[2]["source"]["rule_id"] = "geometric-mean-strength"
    sites[0]["site_role"] = sites[1]["site_role"] = "donor"
    with pytest.raises(ParameterError, match="active donor-acceptor self edge"):
        Parameters.from_mapping(doc)


@pytest.mark.parametrize(("rule", "roles"), [
    ("wolbach-sandler", ("donor",) * 4),
    ("geometric-mean-strength", ("inert", None, None, None)),
])
def test_association_rule_refuses_incompatible_declared_roles(rule: str, roles: tuple[str | None, ...]) -> None:
    doc = cross_association.document(rule=True)
    topology = doc["topology"]
    for edge in topology["edges"][2:]:
        edge["source"]["rule_id"] = rule
    for site, role in zip(topology["sites"], roles, strict=True):
        if role is not None:
            site["site_role"] = role
    with pytest.raises(ParameterError, match="unlike donor-acceptor endpoints"):
        Parameters.from_mapping(doc)


@pytest.mark.parametrize("rule", ["wolbach-sandler", "arithmetic-energy-geometric-volume"])
@pytest.mark.parametrize("family", [ParameterFamily.AssociationEnergyOverK, ParameterFamily.AssociationVolume])
def test_constant_association_rule_output_cannot_be_active(rule: str, family: ParameterFamily) -> None:
    doc = cross_association.document(rule=True)
    for edge in doc["topology"]["edges"][2:]:
        edge["source"]["rule_id"] = rule
    parameters = Parameters.from_mapping(doc)
    with pytest.raises(ParameterError, match="unconsumed law-owned coordinate"):
        Mixture(parameters, active_parameters=[ActiveParameter(family, [3, 12])])


@pytest.mark.parametrize("rule", ["wolbach-sandler", "arithmetic-energy-geometric-volume"])
@pytest.mark.parametrize(("field", "family"), [
    ("energy_over_k", ParameterFamily.AssociationEnergyOverK),
    ("volume", ParameterFamily.AssociationVolume),
])
def test_constant_association_rule_carries_self_edge_action(rule: str, field: str, family: ParameterFamily,
                                                         evidence: Any) -> None:
    doc = cross_association.document(rule=True)
    edges = doc["topology"]["edges"]
    for edge in edges[2:]:
        edge["source"]["rule_id"] = rule
    slots = [1, 4]  # Reciprocal ethanol self-edge slots in the four-site declaration.
    temperature, density, composition = 300.0, 1000.0, (0.5, 0.5)
    model = Mixture(Parameters.from_mapping(doc), active_parameters=[ActiveParameter(family, slots)])
    direction = DensityActionDirection(composition=(0.0, 0.0),
                                       parameter=[ParameterActionDirection(family, slots, 1.0)])
    result = model.density_actions(temperature, density, x=composition,
                                   observables=[_core.PropertyObservable.ResidualEnthalpy],
                                   directions=[direction]).results[0]
    assert result.status == _core.PropertyActionStatus.Available and result.action is not None

    def enthalpy(delta: float) -> float:
        trial = deepcopy(doc)
        trial["topology"]["edges"][0][field]["value"]["magnitude"] += delta
        return Mixture(Parameters.from_mapping(trial)).state(temperature, rho=density, x=composition).residual_enthalpy

    magnitude = edges[0][field]["value"]["magnitude"]
    steps = [magnitude * fraction for fraction in (1e-3, 2.5e-4)]
    differences = [(enthalpy(step) - enthalpy(-step)) / (2 * step) for step in steps]
    errors = [abs(slope - result.action) / max(1.0, abs(result.action)) for slope in differences]
    # Design §5's central-difference ladder criterion for association-rule actions.
    evidence.compare(f"association-rule/{rule}/self-{field}", result.action, differences[-1],
                     steps=steps, differences=differences, normalized_errors=errors, criterion=1e-6)
    assert min(errors) <= 1e-6
    assert errors[0] <= 1e-6 or errors[1] <= 0.35 * errors[0]


@pytest.mark.parametrize("scale", ["", "diameter_cubed", 1, None])
def test_association_volume_scale_is_closed(scale: object) -> None:
    doc = cross_association.document(rule=True)
    doc["model_families"][1]["association_volume_scale"] = scale
    with pytest.raises(ParameterError, match="unknown association_volume_scale"):
        Parameters.from_mapping(doc)


def test_association_volume_scale_refuses_unsupported_combinations() -> None:
    doc = cross_association.document(rule=True)
    family = doc["model_families"][1]
    family["association_volume_scale"] = "diameter-cubed"
    with pytest.raises(ParameterError, match="incompatible with wolbach-sandler"):
        Parameters.from_mapping(doc)
    for edge in doc["topology"]["edges"]:
        if edge["source"]["kind"] == "combining-rule":
            edge["source"]["rule_id"] = "arithmetic-energy-geometric-volume"
    doc["pairs"][0]["coefficients"].append({
        "identity": "nonzero-l", "family": "l_ij", "value": cross_association.value(0.02, "dimensionless"),
    })
    with pytest.raises(ParameterError, match="identically zero l_ij"):
        Parameters.from_mapping(doc)
    family.update(choice="none", association_volume_scale="sigma-cubed")
    doc["topology"] = {}
    with pytest.raises(ParameterError, match="requires general-site association"):
        Parameters.from_mapping(doc)


@pytest.mark.parametrize(("intercept", "linear", "reciprocal", "accepted"), [
    pytest.param(0.0, None, None, True, id="zero-constant"),
    pytest.param(0.0, 0.0, 0.0, True, id="zero-polynomial-and-reciprocal"),
    pytest.param(0.02, None, None, False, id="nonzero-intercept"),
    pytest.param(0.0, 1e-4, None, False, id="nonzero-linear"),
    pytest.param(0.0, None, 1.0, False, id="nonzero-reciprocal"),
])
def test_diameter_cubed_requires_zero_lij_law(
    intercept: float, linear: float | None, reciprocal: float | None, accepted: bool,
) -> None:
    doc = cross_association.document(rule=True)
    doc["model_families"][1]["association_volume_scale"] = "diameter-cubed"
    for edge in doc["topology"]["edges"]:
        if edge["source"]["kind"] == "combining-rule":
            edge["source"]["rule_id"] = "arithmetic-energy-geometric-volume"
    value = cross_association.value
    coefficients = doc["pairs"][0]["coefficients"]
    lij = {"identity": "unlike-size", "family": "l_ij"}
    coefficients.append({**lij, "value": value(0.0, "dimensionless")})
    scalar = Mixture(Parameters.from_mapping(doc)) if accepted else None

    law: dict[str, Any] = {
        "form": "polynomial-plus-reciprocal-temperature",
        "reference_temperature": value(300.0, "kelvin"),
        "terms": [{"power": 0, "coefficient": {"identity": "l0", "value": value(intercept, "dimensionless")}}],
    }
    if linear is not None:
        law["terms"].append({"power": 1, "coefficient": {"identity": "l1", "value": value(linear, "1 / kelvin")}})
    if reciprocal is not None:
        law["reciprocal_temperature_slope"] = {"identity": "ls", "value": value(reciprocal, "kelvin")}
    coefficients[-1] = {**lij, "temperature_law": law}
    if scalar is None:
        with pytest.raises(ParameterError, match="identically zero l_ij on active site pairs"):
            Parameters.from_mapping(doc)
        return

    model = Mixture(Parameters.from_mapping(doc))
    zero_scalar, zero_law = (m.state(325.0, rho=100.0, x=[0.4, 0.6]) for m in (scalar, model))
    assert zero_law.pressure == zero_scalar.pressure
    assert zero_law.association == zero_scalar.association
    assert zero_law.site_fractions == zero_scalar.site_fractions
    assert zero_law.log_fugacity_coefficient == zero_scalar.log_fugacity_coefficient


def test_association_volume_scale_default_and_pressure_closure() -> None:
    doc = cross_association.document(rule=True)
    parameters = Parameters.from_mapping(doc, components=["water"])
    doc["model_families"][1]["association_volume_scale"] = "sigma-cubed"
    explicit = Parameters.from_mapping(doc, components=["water"])
    legacy, sigma = (Pure(p).state(298.15, rho=100.0) for p in (parameters, explicit))

    def values(state: _core.State) -> list[float]:
        assert state.log_fugacity_coefficient is not None
        log_phi = state.log_fugacity_coefficient[0]
        assert log_phi is not None
        return [*state.site_fractions, state.association, state.pressure, log_phi]

    assert [v.hex() for v in values(legacy)] == [v.hex() for v in values(sigma)]
    doc["model_families"][1]["association_volume_scale"] = "diameter-cubed"
    parameters = Parameters.from_mapping(doc, components=["water"])
    reloaded = Parameters.from_mapping(document_mapping(parameters), components=parameters.component_ids)
    assert native(parameters) == native(reloaded)
    model = Pure(reloaded)
    direct = model.state(298.15, rho=100.0)
    assert direct.association != pytest.approx(legacy.association, rel=1e-12)
    # Clapeyron 0.6.28 PCSAFT(["water"]), V=0.01 m³, T=298.15 K, n=1 mol.
    # Scale bondvol by (Clapeyron.d(model, V, T, z)[1] / sigma)^3 = 0.9910176842920706.
    # X, a_assoc, pressure and log(VT_fugacity_coefficient), in that order.
    reference = [0.8296917354380332, 0.8296917354380332, -0.20309383596885056, 201753.17987597865, -0.1987367357684466]
    assert values(direct) == pytest.approx(reference, rel=1e-12, abs=1e-12)
    closed = model.state(298.15, P=direct.pressure, phase="vapor")
    assert closed.molar_density == pytest.approx(direct.molar_density, rel=1e-12)
    assert values(closed) == pytest.approx(values(direct), rel=1e-12, abs=1e-12)


def packet(name: str) -> dict[str, Any]:
    result: dict[str, Any] = json.loads((packet_path(name) / "parameters/parameters.json").read_text())
    return result


@pytest.mark.parametrize(("packet_id", "component", "name"), [
    ("feos-gross-sadowski-2002/1", "methanol", "2B"),
    ("pahlavanzadeh-2013-mdea/1", "water_4C", "4C"),
])
def test_association_scheme_matches_retained_packet(packet_id: str, component: str, name: str) -> None:
    document = packet(packet_id)
    hand = Parameters.from_mapping(document, components=[component])
    edge = next(e for e in document["topology"]["edges"]
                if e["endpoint_a"]["component_id"] == e["endpoint_b"]["component_id"] == component)
    document["topology"] = association_schemes.scheme(
        component, name, energy_over_k=edge["energy_over_k"]["value"]["magnitude"],
        volume=edge["volume"]["value"]["magnitude"],
        identity_prefix=f"association/{component}/a/{component}/b", provenance=edge["source"]["provenance"],
    )
    built = Parameters.from_mapping(document, components=[component])
    assert built.site_ids == hand.site_ids
    assert native(built) == native(hand)


@pytest.mark.parametrize(("name", "minority", "sites", "other_end"), [
    ("1A", None, [("a", "self", 1)], "a"),
    ("3B", "donor", [("a", "donor", 1), ("b", "acceptor", 2)], "b"),
    ("3B", "acceptor", [("a", "donor", 2), ("b", "acceptor", 1)], "b"),
])
def test_association_scheme_matches_literal_topology(
    name: str, minority: str | None, sites: list[tuple[str, str, int]], other_end: str,
) -> None:
    document = packet("feos-gross-sadowski-2002/1")
    citation = {"locator": "Huang and Radosz (1990), Table VII"}
    document["topology"] = {
        "sites": [{"component_id": "methanol", "site_id": site, "site_role": role, "multiplicity": count,
                   "provenance": citation} for site, role, count in sites],
        "edges": [{
            "endpoint_a": {"component_id": "methanol", "site_id": "a"},
            "endpoint_b": {"component_id": "methanol", "site_id": other_end},
            "source": {"kind": "explicit", "provenance": citation},
            "energy_over_k": {"identity": "test/energy_over_k", "value": {"magnitude": 2000.0, "unit": "kelvin"}},
            "volume": {"identity": "test/volume", "value": {"magnitude": 0.03, "unit": "dimensionless"}},
        }],
    }
    hand = Parameters.from_mapping(document, components=["methanol"])
    topology = association_schemes.scheme("methanol", name, energy_over_k=2000.0, volume=0.03,
                                          identity_prefix="test", provenance=citation, minority=minority)
    assert topology == document["topology"]
    document["topology"] = topology
    built = Parameters.from_mapping(document, components=["methanol"])
    assert native(built) == native(hand)


@pytest.mark.parametrize(("changes", "message"), [
    ({"name": "2C"}, "unknown association scheme"),
    ({"name": "3B"}, "minority"),
    ({"name": "3B", "minority": "both"}, "minority"),
    ({"minority": "donor"}, "minority"),
    ({"component_id": ""}, "component_id"),
    ({"identity_prefix": " "}, "identity_prefix"),
    ({"energy_over_k": float("nan")}, "energy_over_k"),
    ({"volume": -0.01}, "volume"),
    ({"volume": float("inf")}, "volume"),
    ({"provenance": []}, "provenance"),
])
def test_association_scheme_refuses_invalid_declarations(changes: dict[str, Any], message: str) -> None:
    inputs: dict[str, Any] = {"component_id": "sample", "name": "2B", "energy_over_k": 2000.0, "volume": 0.03,
                            "identity_prefix": "sample", "provenance": {"locator": "check"}}
    with pytest.raises(ParameterError, match=message):
        association_schemes.scheme(**(inputs | changes))


def test_association_presets_remain_refused() -> None:
    document = packet("feos-gross-sadowski-2002/1")
    document["topology"]["presets"] = [{"component_id": "methanol", "scheme": "2B"}]
    with pytest.raises(ParameterError, match=r"topology\.presets is not supported"):
        Parameters.from_mapping(document, components=["methanol"])


def write_packet(root: Path, name: str, document: dict[str, Any], manifest: str = "") -> None:
    path = root / name / "parameters/parameters.json"
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(document))
    if manifest:
        (root / name / "packet.toml").write_text(manifest)


def test_association_volume_scale_is_model_wide_across_packets(tmp_path: Path) -> None:
    legacy = cross_association.document([cross_association.NONE])
    write_packet(tmp_path, "legacy/1", legacy)
    marked = deepcopy(legacy)
    marked["model_families"][1]["association_volume_scale"] = "sigma-cubed"
    write_packet(tmp_path, "sigma/1", marked)
    marked["model_families"][1]["association_volume_scale"] = "diameter-cubed"
    write_packet(tmp_path, "diameter/1", marked)
    merged = parameter_document(tmp_path, [("legacy/1", ["ethanol"]), ("sigma/1", ["water"])])
    assert merged["model_families"] == legacy["model_families"]
    with pytest.raises(ParameterError, match="association model.*conflicts"):
        parameter_document(tmp_path, [("legacy/1", ["ethanol"]), ("diameter/1", ["water"])])


def test_packet_refuses_duplicate_association_volume_scales(tmp_path: Path) -> None:
    document = cross_association.document([cross_association.NONE])
    family = next(r for r in document["model_families"] if r["kind"] == "association")
    family["association_volume_scale"] = "diameter-cubed"
    document["model_families"].append({**family, "association_volume_scale": "sigma-cubed"})
    write_packet(tmp_path, "duplicate/1", document)
    with pytest.raises(ParameterError, match="duplicate model choice association"):
        parameter_document(tmp_path, [("duplicate/1", ["ethanol", "water"])])


def outside(parameters: Parameters, T: float, P: float | None = None) -> list[tuple[str, str, str, float]]:
    """(packet, domain, variable, bound) of each violation of the equimolar mixture."""
    count = len(parameters.component_ids)
    model = Pure(parameters) if count == 1 else Mixture(parameters)
    return [(r.packet, r.domain_id, r.variable, r.bound) for r in model.outside_domains([1 / count] * count, T=T, P=P)]


def test_methanol_hexane_from_two_packets_equals_the_hand_edited_document() -> None:
    alc, alk = packet("feos-gross-sadowski-2002/1"), packet("gross-sadowski-2001/3")
    alc["components"] += [c for c in alk["components"] if c["component_id"] == "hexane"]
    alc["pairs"] = [{"component_id_a": "methanol", "component_id_b": "hexane", "coefficients": [
        {"identity": "pair/methanol/hexane/k_ij", "family": "k_ij", "value": {"magnitude": 0.03, "unit": "dimensionless"}}]}]
    hand = Parameters.from_mapping(alc, components=["methanol", "hexane"])
    built = Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2002/1", ["methanol"]), ("gross-sadowski-2001/3", ["hexane"])],
                                    k_ij={("methanol", "hexane"): 0.03})
    assert native(built) == native(hand)
    feed = eq.MoleFractions({"methanol": 0.5, "hexane": 0.5})
    split = eq.solve_equilibrium(Mixture(built), eq.Problem(phases=eq.Discover(), T=250.0, P=1.0e5, feed=feed))
    assert split.phase_count == 2


def test_set_k_ij_replaces_the_stored_pair() -> None:
    doc = packet("gross-2001-methane-ethane/3")
    doc["pairs"][0]["coefficients"][0]["value"]["magnitude"] = 0.02
    hand = Parameters.from_mapping(doc, components=["methane", "ethane"])
    built = Parameters.from_packets(PACKETS, [("gross-2001-methane-ethane/3", ["methane", "ethane"])],
                                    k_ij={("methane", "ethane"): 0.02})
    assert native(built) == native(hand)
    assert [(e[0], e[3]) for e in native(built)[-1] if e[1] == "k_ij"] == [("pair/ethane/methane/k_ij", 0.02)]


def test_polar_and_nonpolar_packets_are_refused_by_their_model_family() -> None:
    with pytest.raises(ParameterError, match="polar model .* conflicts"):
        Parameters.from_packets(PACKETS, [("gross-vrabec-2006/1", ["acetone"]), ("gross-sadowski-2001/3", ["hexane"])])


def test_cation_mixing_with_zero_dodecane_preserves_aqueous_state() -> None:
    doc = packet("figiel-2025-chloride-mixture-refit/2")
    names = [c["component_id"] for c in doc["components"]]
    aqueous = Parameters.from_mapping(doc)
    doc["components"].append(next(c for c in packet("gross-sadowski-2001/3")["components"] if c["component_id"] == "dodecane"))
    doc["components"][-1]["coefficients"].append({"identity": "component/dodecane/relative_permittivity",
        "family": "relative_permittivity", "value": {"magnitude": 2.0, "unit": "dimensionless"}})
    doc["components"][-1]["coefficients"].append({"identity": "component/dodecane/solvation_factor",
        "family": "solvation_factor", "value": {"magnitude": 1.0, "unit": "dimensionless"}})
    for name in names:
        doc["pairs"].append({"component_id_a": name, "component_id_b": "dodecane", "coefficients": [
            {"identity": f"pair/{name}/dodecane/k_ij", "family": "k_ij", "value": {"magnitude": 0.0, "unit": "dimensionless"}}]})
        doc["topology"]["no_cross_association"].append({"component_id_a": name, "component_id_b": "dodecane",
            "provenance": {"locator": "#781 explicit inactive cross association"}})
    extended = Parameters.from_mapping(doc)
    amounts = [1 / aqueous.molar_masses[0], 0.2, 0.1, 0.4, 0.1, 1.35, 0.05]
    x = [n / sum(amounts) for n in amounts]
    old = Mixture(aqueous).state(298.15, rho=30000, x=x)
    new = Mixture(extended).state(298.15, rho=30000, x=[*x, 0.0])
    assert old.residual_helmholtz == new.residual_helmholtz
    assert old.cation_mixing == new.cation_mixing != 0

    doc.pop("cation_mixing")
    mixing = doc["ion_mixing"] = ion_mixing_document()["ion_mixing"]
    mixing["solvents"].append("dodecane")
    mixing["electrostatic_mixing"] = "unsymmetrical"
    mixing["a_phi"] = dict(identity="water/slope", reference_solvent="water",
                           value=dict(magnitude=.39, unit="kilogram ** 0.5 / mole ** 0.5"))
    chosen = ["water", "lithium-cation", "magnesium-cation", "chloride-anion", "dodecane"]
    blend = Mixture(Parameters.from_mapping(doc, components=chosen))
    organic = blend.state(298.15, rho=3000, x=[0., 1e-6, 1e-6, 3e-6, .999995])
    assert organic.cation_mixing < 0


def test_born_solvent_entries_follow_the_selected_components(tmp_path: Path) -> None:
    packet_id = "mea-co2-h2o-nine-species-estimation/3"
    doc = packet(packet_id)
    water = next(c for c in doc["components"] if c["component_id"] == "water")
    water["fixed"]["born_solvent"] = {"value": {"magnitude": 1, "unit": "dimensionless"}}
    names = ["carbon-dioxide", "water"]

    def markers(p: Parameters) -> list[Any]:
        return [(index, magnitude, unit) for _, field, index, magnitude, unit in native(p)[-1]
                if field == "born_solvent"]

    assert markers(Parameters.from_mapping(doc, components=names)) == [((1,), 1.0, "dimensionless")]
    assert markers(Parameters.from_mapping(doc, components=names[:1])) == [((0,), 0.0, "dimensionless")]
    target = tmp_path / packet_id / "parameters/parameters.json"
    target.parent.mkdir(parents=True)
    target.write_text(json.dumps(doc))
    assert markers(Parameters.from_packets(tmp_path, [(packet_id, names[:1])])) == [((0,), 0.0, "dimensionless")]


def test_entries_read_before_reassignment_stay_valid() -> None:
    """#1100: entries are copies; a list read earlier once dangled after the setter replaced the vector and aborted the process."""
    d: Any = Parameters.from_mapping(packet("gross-sadowski-2001/3"), components=["methane", "ethane"])._document
    earlier = d.entries
    expected = [(e.identity, e.magnitude) for e in earlier]
    d.entries = d.entries
    d.entries = earlier
    assert [(e.identity, e.magnitude) for e in earlier] == expected == [(e.identity, e.magnitude) for e in d.entries]


def test_ion_mole_fraction_bound() -> None:
    nacl = Mixture(Parameters.from_packets(PACKETS, [("figiel-yu-held-2025/4", AQUEOUS)]))
    records = nacl.outside_domains([0.6, 0.2, 0.2])
    assert len(records) == 1
    assert records[0].variable == "ion_mole_fraction"
    assert records[0].side == "above"
    assert records[0].bound == 0.38
    assert records[0].value == pytest.approx(0.4, rel=1e-12)
    assert records[0].unit == "dimensionless"


def test_packet_composition_bounds() -> None:
    """Verify species molality and 2:1 ionic strength; no EOS validation claim."""
    def mixture(packet_id: str, names: list[str]) -> Mixture:
        packet_path(packet_id)
        return Mixture(Parameters.from_packets(PACKETS, [(packet_id, names)]))

    def fields(r: _core.OutsideDomain) -> dict[str, Any]:
        return dict(packet=r.packet, domain_id=r.domain_id, variable=r.variable, side=r.side,
                    bound=r.bound, value=r.value, unit=r.unit, **({"solute": r.solute} if r.solute else {}))

    refit = "figiel-2025-chloride-mixture-refit/3"
    hcl = mixture(refit, ["water", "hydronium-cation", "chloride-anion"])
    # One kilogram of solvent and stoichiometric ion amounts, normalized independently.
    water_moles = 1 / hcl.parameters.molar_masses[0]
    for molality in (8.0, 5.0):
        total = water_moles + 2 * molality
        records = hcl.outside_domains([water_moles / total, molality / total, molality / total])
        if molality == 5:
            assert records == []
        else:
            assert len(records) == 1
            assert fields(records[0]) == {"packet": refit, "domain_id": "hydrogen-chloride-298-15-k",
                "solute": "hydronium-cation",
                "variable": "solute_molality", "side": "above",
                "bound": 7.0,
                "value": pytest.approx(8.0, rel=1e-12), "unit": "mole / kilogram"}

    mgcl2 = mixture(refit, ["water", "magnesium-cation", "chloride-anion"])
    water_moles = 1 / mgcl2.parameters.molar_masses[0]
    for molality in (3.4, 3.2):
        total = water_moles + 3 * molality
        records = mgcl2.outside_domains([water_moles / total, molality / total, 2 * molality / total])
        if molality == 3.2:
            assert records == []  # I = 9.6 must not trigger the absent lithium fit's 8.3 maximum.
        else:
            assert len(records) == 1
            assert fields(records[0]) == {"packet": refit, "domain_id": "issue-575-chloride-brine-298-15-k",

                "variable": "ionic_strength", "side": "above",
                "bound": 9.9, "value": pytest.approx(10.2, rel=1e-12), "unit": "mole / kilogram"}

    held = "held-2014-strategy2/2"
    nacl = mixture(held, ["water", "sodium-cation", "chloride-anion"])
    water_moles = 1 / nacl.parameters.molar_masses[0]
    total = water_moles + 2 * 0.0005
    records = nacl.outside_domains([water_moles / total, 0.0005 / total, 0.0005 / total])
    assert len(records) == 1
    assert fields(records[0]) == {"packet": held, "domain_id": "held-2014-chlorides-298-15-k-1-bar",
        "solute": "sodium-cation",
        "bound": 0.001, "variable": "solute_molality", "side": "below",
        "value": pytest.approx(0.0005, rel=1e-12), "unit": "mole / kilogram"}

    # A's sodium bound must not apply when B supplies sodium, although sodium is in the final model.
    other = "held-2014-strategy2/1"
    # Cross-packet pairs are explicit inputs; retain B's published coefficients unchanged.
    cross_pairs = {(p["component_id_a"], p["component_id_b"]): c["value"]["magnitude"]
                   for p in packet(other)["pairs"] for c in p["coefficients"]
                   if "sodium-cation" in (p["component_id_a"], p["component_id_b"]) and c["family"] == "k_ij"}
    mixed = Mixture(Parameters.from_packets(PACKETS,
        [(held, ["water", "chloride-anion"]), (other, ["sodium-cation"])], k_ij=cross_pairs))
    water_moles = 1 / mixed.parameters.molar_masses[0]
    total = water_moles + 2 * 5.0
    records = mixed.outside_domains([water_moles / total, 5.0 / total, 5.0 / total])
    assert len(records) == 1
    assert fields(records[0]) == {"packet": other, "domain_id": "held-2014-chlorides-298-15-k-1-bar",
        "solute": "sodium-cation",
        "bound": 4.5, "variable": "solute_molality", "side": "above",
        "value": pytest.approx(5.0, rel=1e-12), "unit": "mole / kilogram"}


@pytest.fixture
def held_document_wide_model() -> Mixture:
    ids = ["water", "sodium-cation", "chloride-anion"]
    packet_path("held-2014-strategy2/2")
    document = parameter_document(PACKETS, [("held-2014-strategy2/2", ids)])
    document["document_id"] = "document-conditions"
    document["domains"] = [{"domain_id": "document-conditions", "kind": "reported-conditions",
                           "temperature_min": 298.15, "temperature_max": 298.15, "temperature_unit": "kelvin",
                           "pressure_min": 1, "pressure_max": 1, "pressure_unit": "bar"}]
    return Mixture(Parameters.from_mapping(document))


def test_state_domain_warning(held_document_wide_model: Mixture) -> None:
    model = held_document_wide_model
    water = 1 / model.parameters.molar_masses[0]
    inside = [water / (water + 2), 1 / (water + 2), 1 / (water + 2)]
    outside = [water / (water + 10), 5 / (water + 10), 5 / (water + 10)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.state(298.15, P=100000, x=inside, phase="liquid").domain_violations is None
        with pytest.raises(DomainWarning, match="temperature=300 above 298.15 kelvin"):
            model.state(300, P=100000, x=inside, phase="liquid")

    with pytest.warns(DomainWarning) as caught:
        state = model.state(300, P=90000, x=outside, phase="liquid")
    assert len(caught) == 1
    assert state.domain_violations is not None
    held = ("held-2014-strategy2/2", "held-2014-chlorides-298-15-k-1-bar")
    assert [(r.packet, r.domain_id, r.variable, r.bound, r.side) for r in state.domain_violations] == [
        ("document-conditions", "document-conditions", "temperature", 298.15, "above"),
        ("document-conditions", "document-conditions", "pressure", 100000, "below"),
        (*held, "temperature", 298.15, "above"), (*held, "pressure", 100000, "below"),
        (*held, "solute_molality", 4.5, "above")]
    assert [r.value for r in state.domain_violations] == pytest.approx([300, 90000, 300, 90000, 5])

    with pytest.warns(DomainWarning) as caught:
        batch = model.states([298.15, 300, -1], P=100000, x=inside, phase="liquid")
    assert len(caught) == 1
    assert batch.domain_violations is not None
    assert [(r.row, r.variable) for r in batch.domain_violations] == [(1, "temperature")] * 2  # document and Held

    with pytest.warns(DomainWarning, match="pressure=90000 below 100000 pascal"):
        actions = model.pressure_actions(298.15, 90000, x=inside, phase="liquid",
                                         observables=[_core.PropertyObservable.ResidualEnthalpy], directions=[])
    assert actions.domain_violations is not None
    assert [r.variable for r in actions.domain_violations] == ["pressure"] * 2


def test_domain_warning_equilibrium_phases() -> None:
    document = packet("gross-sadowski-2001/3")
    document["domains"].append({"domain_id": "pressure-test", "kind": "fit-range", "pressure_max": 1, "pressure_unit": "bar"})
    model = Mixture(Parameters.from_mapping(document, components=["methane", "ethane"]))
    feed = eq.Amounts({"methane": 0.5, "ethane": 0.5})
    with pytest.warns(DomainWarning) as caught:
        result = eq.tp_flash(model, T=190, P=1e6, feed=feed)
    assert len(caught) == 1
    assert result.success and result.phase_count == 2
    assert result.domain_violations is not None
    assert [(r.phase, r.variable, r.value, r.bound) for r in result.domain_violations] == [
        (0, "pressure", 1e6, 1e5), (1, "pressure", 1e6, 1e5)]


def test_driving_force_domains_follow_each_snapshot() -> None:
    doc = packet("gross-2001-methane-ethane/3")
    doc["domains"].append({"domain_id": "pressure-test", "kind": "fit-range", "pressure_max": 1, "pressure_unit": "bar"})
    model = Mixture(Parameters.from_mapping(doc, components=["methane", "ethane"]))
    donor = eq.PhaseSnapshot(T=320, P=1e5, x=(0.4, 0.6), kind="vapor")
    receiver = eq.PhaseSnapshot(T=320, P=2e5, x=(0.5, 0.5), kind="vapor")
    law = eq.Reaction({"methane": -1, "ethane": 1}, equilibrium_constant=1)
    with pytest.warns(DomainWarning, match="methane-fit-range") as caught:
        reaction = eq.reaction_affinity(model, donor, law, conserved_rows=[{"methane": 1, "ethane": 1}])
    assert len(caught) == 1 and reaction.affinity_over_rt is not None and reaction.affinity_j_per_mol is not None
    assert sorted((v.phase, v.value, v.bound) for v in reaction.domain_violations or ()) == [(0, 320, 300), (0, 320, 305)]
    with pytest.warns(DomainWarning, match="pressure-test") as caught:
        transfer = eq.phase_transfer_driving_force(model, donor, receiver, {"methane": 1})
    assert len(caught) == 1 and transfer.affinity_over_rt is not None and transfer.affinity_j_per_mol is not None
    assert sorted((v.phase, v.value, v.bound) for v in transfer.domain_violations or ()) == [
        (0, 320, 300), (0, 320, 305), (1, 320, 300), (1, 320, 305), (1, 2e5, 1e5)]


def test_unknown_domain_reports_nothing() -> None:
    document = packet("gross-2001-methane-ethane/3")
    document["domains"] = [d for d in document["domains"] if d["kind"] == "unknown"]
    model = Mixture(Parameters.from_mapping(document))
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.state(330, P=1e5, x=[0.5, 0.5]).domain_violations is None
    with pytest.raises(ParameterError, match="phase mole fractions"):
        model.outside_domains([1])


def test_materialized_domain_component_selection(tmp_path: Path) -> None:
    """Propane narrowed from methane and propane keeps its own 85 to 523 K range, not methane's 97 to 300 K."""
    source = packet("gross-sadowski-2001/4")
    source["domains"].append({"domain_id": "document-temperature", "kind": "fit-range",
                              "temperature_min": 80, "temperature_unit": "kelvin"})
    write_packet(tmp_path, "test/1", source)
    doc: dict[str, Any] = parameter_document(tmp_path, [("test/1", ["methane", "propane"])])
    fit, wide = (("test/1", "propane-fit-range", "temperature", 85), ("test/1", "document-temperature", "temperature", 80))
    propane = Parameters.from_mapping(doc, components=["propane"])
    assert outside(propane, 310) == []
    assert outside(propane, 84) == [fit]
    assert sorted(outside(propane, 79)) == sorted([fit, wide])

    doc["materialization"][0].pop("document_wide_domains")
    assert outside(Parameters.from_mapping(doc, components=["propane"]), 79) == [fit]


def test_materialized_domain_ids_are_packet_local(tmp_path: Path) -> None:
    """Two packets bound one domain id differently; each bound follows its own packet's consumed citations."""
    names = ["methane", "ethane"]
    for name, maximum in zip(names, (290, 280)):
        doc = packet("gross-2001-methane-ethane/4")
        doc["domains"].append({"domain_id": "local-range", "kind": "fit-range",
                               "temperature_max": maximum, "temperature_unit": "kelvin",
                               "pressure_min": 1.1, "pressure_unit": "bar"})
        if name == "ethane":
            component = next(c for c in doc["components"] if c["component_id"] == name)
            component["coefficients"][0]["provenance"] = {"domain_id": "local-range"}
        else:  # Cited by the one base model both packets share, which this packet supplies first.
            next(r for r in doc["model_families"] if r["kind"] == "base")["provenance"] = {"domain_id": "local-range"}
        write_packet(tmp_path, f"{name}/1", doc)

    saved = parameter_document(tmp_path, [(f"{name}/1", [name]) for name in names],
                               k_ij={("methane", "ethane"): 0.0})
    methane = [("methane/1", "local-range", "temperature", 290), ("methane/1", "local-range", "pressure", 110000)]
    ethane = [("ethane/1", "local-range", "temperature", 280), ("ethane/1", "local-range", "pressure", 110000)]
    for components, expected in ((names, methane + ethane), (["methane"], methane), (["ethane"], methane + ethane)):
        parameters = Parameters.from_mapping(saved, components=components)
        model = Pure(parameters) if len(components) == 1 else Mixture(parameters)
        with pytest.warns(DomainWarning) as caught:
            state = model.state(300, P=100000, x=[1 / len(components)] * len(components), phase="vapor")
        assert len(caught) == 1 and state.domain_violations is not None
        assert [(r.packet, r.domain_id, r.variable, r.bound) for r in state.domain_violations] == expected


def test_document_wide_domain_shares_its_id_with_an_omitted_citation(tmp_path: Path) -> None:
    """One packet bounds the whole document; the other's same-named bound belongs to an ethanol record left out."""
    ids = ["water", "sodium-cation", "chloride-anion"]
    for name, maximum in (("whole", 295), ("ethanol", 290)):
        doc = packet("figiel-2025-reference-electrolytes/3")
        doc["domains"] = [{"domain_id": "shared", "kind": "fit-range", "temperature_max": maximum, "temperature_unit": "kelvin"}]
        if name == "ethanol":
            next(c for c in doc["components"] if c["component_id"] == name)["coefficients"][0]["provenance"] = {"domain_id": "shared"}
        write_packet(tmp_path, f"{name}/1", doc)
    saved = parameter_document(tmp_path, [("whole/1", ids), ("ethanol/1", ["ethanol"])])
    assert outside(Parameters.from_mapping(saved, components=ids), 298.15) == [("whole/1", "shared", "temperature", 295)]


def test_repeated_packet_reports_each_bound_once() -> None:
    gross = "gross-sadowski-2001/4"
    parameters = Parameters.from_packets(PACKETS, [(gross, ["methane"]), (gross, ["propane"])], k_ij={("methane", "propane"): 0.0})
    assert sorted(outside(parameters, 84)) == [(gross, "methane-fit-range", "temperature", 97), (gross, "propane-fit-range", "temperature", 85)]


def test_limits_stated_only_in_the_parameter_record() -> None:
    """Schick's manifest states no numeric range; its parameter record states 313.2 to 353.2 K."""
    schick = "schick-2023-co2-thf/1"
    for source, parameters in (("schick-2023-co2-thf", Parameters.from_json(PACKETS / schick / "parameters/parameters.json")),
                               (schick, Parameters.from_packets(PACKETS, [(schick, ["co2", "thf"])]))):
        assert outside(parameters, 300) == [(source, "schick-2023-co2-thf-313-353-k", "temperature", 313.2)]
        assert outside(parameters, 330) == []


def test_manifest_and_record_pressure_limits_keep_their_units(tmp_path: Path) -> None:
    doc = packet("gross-2001-propane/4")
    doc["domains"].append({"domain_id": "both", "kind": "fit-range", "pressure_min": 1, "pressure_unit": "bar"})
    write_packet(tmp_path, "test/1", doc, '[[domains]]\ndomain_id = "both"\npressure_max = 150000\npressure_unit = "pascal"\n')
    parameters = Parameters.from_packets(tmp_path, [("test/1", ["propane"])])
    assert outside(parameters, 300, 50000) == [("test/1", "both", "pressure", 100000)]
    assert outside(parameters, 300, 120000) == []
    assert outside(parameters, 300, 160000) == [("test/1", "both", "pressure", 150000)]


def test_composition_limits_come_from_the_manifest() -> None:
    """The refit's record inherits Figiel's 0.38 ion mole fraction, which its manifest does not adopt."""
    ids = ["water", "sodium-cation", "chloride-anion"]
    packet_path("figiel-2025-chloride-mixture-refit/1")
    model = Mixture(Parameters.from_packets(PACKETS, [("figiel-2025-chloride-mixture-refit/1", ids)]))
    assert {r.variable for r in model.outside_domains([0.6, 0.2, 0.2], T=298.15, P=1e5)} == {"ionic_strength"}


@pytest.mark.parametrize("name", ["figiel-2025-reference-electrolytes/3", "figiel-2025-chloride-mixture-refit/3"])
def test_reported_conditions_are_silent(name: str) -> None:
    ids = ["water", "sodium-cation", "chloride-anion"]
    for parameters in (Parameters.from_json(packet_path(name) / "parameters/parameters.json", components=ids),
                       Parameters.from_packets(PACKETS, [(name, ids)])):
        assert Mixture(parameters).outside_domains([0.96, 0.02, 0.02], T=298.15, P=1e5) == []


def test_packets_sharing_a_temperature_law_keep_both_citations(tmp_path: Path) -> None:
    law = {"identity": "shared/k_ij", "family": "k_ij", "provenance": {"domain_id": "law-range"}, "temperature_law": {
        "form": "polynomial-plus-reciprocal-temperature", "reference_temperature": {"magnitude": 300, "unit": "kelvin"},
        "terms": [{"power": 0, "coefficient": {"identity": "shared/k_ij/a0", "value": {"magnitude": 0.01, "unit": "dimensionless"}}}]}}
    sides = {"light/1": (["methane", "ethane"], 290), "heavy/1": (["propane", "butane"], 280)}
    for name, (pair, maximum) in sides.items():
        doc = packet("gross-sadowski-2001/4")
        doc["pairs"] = [{"component_id_a": pair[0], "component_id_b": pair[1], "coefficients": [law]}]
        doc["domains"] = [{"domain_id": "law-range", "kind": "fit-range", "temperature_max": maximum, "temperature_unit": "kelvin"}]
        write_packet(tmp_path, name, doc)
    light, heavy = (pair for pair, _ in sides.values())
    parameters = Parameters.from_packets(tmp_path, [(name, pair) for name, (pair, _) in sides.items()],
                                         k_ij={(a, b): 0.0 for a in light for b in heavy})
    assert outside(parameters, 300) == [("light/1", "law-range", "temperature", 290), ("heavy/1", "law-range", "temperature", 280)]


@pytest.mark.parametrize("order", [1, -1])
def test_omitted_family_keeps_the_declared_family(tmp_path: Path, order: int) -> None:
    """Gross declares no polar family; Schick's explicit ``polar: none`` and its range stay in either order."""
    schick = packet("schick-2023-co2-thf/1")
    schick["domains"].append({"domain_id": "polar-range", "kind": "fit-range", "temperature_min": 350, "temperature_unit": "kelvin"})
    next(r for r in schick["model_families"] if r["kind"] == "polar")["provenance"] = {"domain_id": "polar-range"}
    write_packet(tmp_path, "schick/1", schick)
    write_packet(tmp_path, "gross/1", packet("gross-2001-propane/4"))
    parameters = Parameters.from_packets(tmp_path, [("schick/1", ["co2", "thf"]), ("gross/1", ["propane"])][::order],
                                         k_ij={("co2", "propane"): 0.0, ("thf", "propane"): 0.0})
    assert outside(parameters, 340) == [("schick/1", "polar-range", "temperature", 350)]


@pytest.mark.parametrize("field", ["polynomial-term", "combining-rule-energy", "pair", "fixed"])
def test_unread_fields_report_nothing(tmp_path: Path, field: str) -> None:
    """An uncited domain bounds the whole document, so silence shows each citation is found but not consumed."""
    unread = {"identity": "unread", "value": {"magnitude": 1, "unit": "dimensionless"}, "provenance": {"domain_id": "unread"}}
    domain = {"domain_id": "unread", "kind": "fit-range", "temperature_max": 1, "temperature_unit": "kelvin"}
    components = ["water", "sodium-cation", "chloride-anion", "ethanol"]
    if field == "polynomial-term":
        doc = packet("figiel-2025-reference-electrolytes/3")
        correlation = next(r for r in doc["correlations"] if r["component_id"] == "ethanol" and r["family"] == "relative_permittivity")
        assert correlation["form"] == "constant"
        correlation["terms"] = [{"power": 1, "coefficient": unread}]
    elif field == "combining-rule-energy":
        doc, components = cross_association.document(rule=True), ["ethanol", "water"]
        doc["topology"]["edges"][-1]["energy_over_k"] = unread
    else:
        doc, components = packet("gross-2001-methane-ethane/4"), ["methane", "ethane"]
        if field == "pair":
            doc["pairs"][0]["provenance"] = unread["provenance"]
            write_packet(tmp_path, "test/1", doc | {"domains": [domain]})
            merged = parameter_document(tmp_path, [("test/1", components)], k_ij={("methane", "ethane"): 0.0})
            assert "provenance" in merged["pairs"][0]  # type: ignore[index]
            assert outside(Parameters.from_mapping(merged), 200) == []
            return
        doc["components"][0]["fixed"]["unused"] = unread
    doc["domains"] = [domain]
    assert outside(Parameters.from_mapping(doc, components=components), 200) == []


# Fixed constants the Engine reads from a component record.
FIXED = ("molar_mass", "charge_number", "charged_molecule_ion", "born_solvent")


def mappings(value: Any, path: str = "") -> Iterator[tuple[str, dict[str, Any]]]:
    """Every mapping at or below ``value`` with its path from the nearest record that has an identity."""
    if isinstance(value, dict):
        path = value.get("identity", path)
        yield path, value
        for key, child in value.items():
            if key != "provenance":
                yield from mappings(child, f"{path}/{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from mappings(child, f"{path}/{index}")


def plant_probes(document: dict[str, Any]) -> None:
    """Let every mapping below the document root cite a domain of its own, violated below 3 K."""
    probes = {}
    for key in set(document) - {"provenance", "cation_mixing", "domains", "sources", "materialization"}:
        for path, record in mappings(document[key], key):
            probe = probes[path] = f"probe:{path}"
            cited = record.get("provenance", [])
            record["provenance"] = [*(cited if isinstance(cited, list) else [cited]), {"domain_id": probe}]
    document["domains"] = document.get("domains", []) + [
        {"domain_id": probe, "kind": "fit-range", "temperature_min": 3, "temperature_unit": "kelvin"} for probe in probes.values()]


def probes_in(value: Any) -> set[str]:
    return {record["provenance"][-1]["domain_id"] for _, record in mappings(value) if "provenance" in record}


def consumed_probes(document: dict[str, Any], components: Sequence[str]) -> set[str]:
    """Probes of the declarations whose participants are all selected, from the record fields that name participants."""
    def selected(records: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
        ends = ("component_id", "component_id_a", "component_id_b")
        return [record for record in records if {r[end] for r in (record, record.get("endpoint_a", {}), record.get("endpoint_b", {}))
                                                 for end in ends if end in r} <= set(components)]

    topology = document.get("topology", {})
    chosen = selected(document["components"])
    families = [
        {k: v for k, v in f.items() if k == "provenance" or (f.get("kind") == "permittivity" and f.get("choice") == "solvent-volume-weighting" and k in ("reference_temperature", "reference_pressure"))}
        for f in document["model_families"]]
    declarations = [
        [component.get("coefficients", []) for component in chosen],
        [component.get("fixed", {}).get(name) for component in chosen for name in FIXED],
        selected(document.get("correlations", [])),
        [pair["coefficients"] for pair in selected(document.get("pairs", []))],
        families, document.get("model_coefficients"), document.get("pathway_weight"),
        selected(topology.get("sites", [])), selected(topology.get("no_cross_association", [])),
        [{key: value for key, value in edge.items() if key not in ("endpoint_a", "endpoint_b")} for edge in selected(topology.get("edges", []))],
    ]
    return probes_in(declarations)


ADMITTED = {
    "ascani-2022-case-study-2-electrolyte-lle": "3", "crespo-2021-deea": "3", "figiel-2025-aqueous-iodides": "3",
    "figiel-2025-chloride-mixture-refit": "234", "gross-2001-methane-ethane": "34", "gross-2001-propane": "34", "hda-pc-saft": "1",
    "held-2014-chloride-activity-refit": "12", "held-2014-chloride-mixture-refit": "1", "held-2014-nacl-temperature-refit": "1",
    "held-2014-strategy2": "12", "held-cameretti-sadowski-2008": "34", "khudaida-2026-figure-2-electrolyte-lle": "67",
    "nasrifar-2010-mdea": "1", "schick-2023-co2-thf": "1"}
AQUEOUS = ["water", "sodium-cation", "chloride-anion"]


def msa_document(diameters: Sequence[float], choice: str = "msa-born") -> dict[str, Any]:
    doc = packet("figiel-yu-held-2025/4")
    next(f for f in doc["model_families"] if f["kind"] == "electrolyte")["choice"] = choice
    for name, diameter in zip(AQUEOUS[1:], diameters):
        component = next(c for c in doc["components"] if c["component_id"] == name)
        component["coefficients"].append({
            "identity": f"component/{name}/msa_diameter", "family": "msa_diameter",
            "value": {"magnitude": diameter, "unit": "angstrom"},
        })
    return doc


@pytest.mark.parametrize(("diameters", "choice", "message"), [
    pytest.param((4.25,), "msa-born", "missing component/chloride-anion/msa_diameter", id="partial"),
    pytest.param((4.25, 4.25), "born", "unconsumed component/sodium-cation/msa_diameter", id="debye-huckel"),
    pytest.param((0.0, 4.25), "msa-born", "invalid component/sodium-cation/msa_diameter", id="zero"),
    pytest.param((-1.0, 4.25), "msa-born", "invalid component/sodium-cation/msa_diameter", id="negative"),
])
def test_msa_diameter_admission(diameters: tuple[float, ...], choice: str, message: str) -> None:
    with pytest.raises(ParameterError, match=message):
        Parameters.from_mapping(msa_document(diameters, choice), components=AQUEOUS)


def ion_pair_document(distance: float, doc: dict[str, Any] | None = None) -> dict[str, Any]:
    if doc is None:
        doc = msa_document((3.25, 5.75))
    topology = doc["topology"]
    ends = [{"component_id": component, "site_id": "pair"} for component in AQUEOUS[1:]]
    topology["sites"].extend({**end, "multiplicity": 1} for end in ends)
    topology["edges"].append({
        "endpoint_a": ends[0], "endpoint_b": ends[1], "source": {"kind": "ion-pair"},
        "contact_distance": {"identity": "pair/contact_distance", "value": {"magnitude": distance, "unit": "angstrom"}},
    })
    topology["no_cross_association"] = [
        {"component_id_a": "water", "component_id_b": ion, "provenance": {"locator": "manufactured edge"}}
        for ion in AQUEOUS[1:]
    ]
    return doc


@pytest.mark.parametrize(("field", "value", "reason"), [
    ("contact_distance", None, "contact_distance"),
    ("energy_over_k", {}, "unconsumed energy_over_k"),
    ("volume_correction", {}, "unconsumed volume_correction"),
    ("source", {"kind": "explicit"}, "contact_distance requires"),
    ("endpoint_b", {"component_id": "chloride-anion", "site_id": "absent"}, "missing topology site"),
])
def test_ion_pair_source_admission(field: str, value: Any, reason: str) -> None:
    doc = ion_pair_document(4.25)
    doc["topology"]["edges"][-1][field] = value
    with pytest.raises(ParameterError, match=reason):
        Parameters.from_mapping(doc, components=AQUEOUS)


def bimsa_document(diameter: float = 4.25, distance: float = 3.75) -> dict[str, Any]:
    doc = ion_pair_document(distance, msa_document((diameter, diameter), "symmetric-bimsa"))
    doc["model_coefficients"] = [c for c in doc["model_coefficients"] if c["family"] != "ionic_region_relative_permittivity"]
    electrolyte = next(f for f in doc["model_families"] if f["kind"] == "electrolyte")
    for key in ("c_shell", "c_dielectric"):
        del electrolyte[key]
    for component in doc["components"]:
        component["coefficients"] = [c for c in component["coefficients"] if c["family"] not in ("born_diameter", "solvation_factor")]
        if component["component_id"] in AQUEOUS[1:]:
            component["fixed"]["charge_number"]["value"]["magnitude"] *= 2
    return doc


@pytest.mark.parametrize("defect", ["weighted", "cation-correction", "anion-correction", "unequal", "outside", "missing", "born"])
def test_symmetric_bimsa_admission(defect: str) -> None:
    doc = bimsa_document(distance=4.25)
    sites = doc["topology"]["sites"]
    ions = [c for c in doc["components"] if c["component_id"] in AQUEOUS[1:]]
    reason = "unweighted and uncorrected"
    if defect == "weighted":
        for site in sites[-2:]:
            site["pathway"] = "weighted"
        weight = pathway_weight.document(("sym", "single"))["pathway_weight"]
        weight["loading"] = {"numerator": AQUEOUS[1], "denominator": AQUEOUS[0]}
        doc["pathway_weight"] = weight
    elif defect.endswith("correction"):
        sites[-2 if defect == "cation-correction" else -1]["symmetric_reactive_site_correction"] = True
    elif defect == "unequal":
        ions[0]["coefficients"][-1]["value"]["magnitude"] = 4.5
        reason = "equal positive"
    elif defect == "outside":
        doc["topology"]["edges"][-1]["contact_distance"]["value"]["magnitude"] = math.nextafter(4.25, math.inf)
        reason = "0 < a <= D"
    elif defect == "missing":
        for ion in ions:
            ion["coefficients"].pop()
        reason = "explicit msa_diameter"
    else:
        ions[0]["coefficients"].append({"identity": "excluded-born", "family": "born_diameter",
                                        "value": {"magnitude": 4.25, "unit": "angstrom"}})
        reason = "unconsumed .*born"
    with pytest.raises(ParameterError, match=reason):
        Parameters.from_mapping(doc, components=AQUEOUS)


def test_ion_pair_length_admission() -> None:
    with pytest.raises(ParameterError, match="contact_distance"):
        Parameters.from_mapping(ion_pair_document(0.0), components=AQUEOUS)
    doc = ion_pair_document(4.25)
    doc["topology"]["edges"][-1]["contact_distance"]["value"]["unit"] = "kelvin"
    with pytest.raises(ParameterError, match="angstrom"):
        Parameters.from_mapping(doc, components=AQUEOUS)
    doc = ion_pair_document(4.25)
    doc["topology"]["edges"][-1]["contact_distance"]["identity"] = "association/water/a/water/b/volume"
    with pytest.raises(ParameterError, match="duplicate association identity"):
        Parameters.from_mapping(doc, components=AQUEOUS)


def solvent_volume_weighting_document() -> dict[str, Any]:
    doc = deepcopy(packet("figiel-2025-reference-electrolytes/3"))
    doc["model_coefficients"] = [c for c in doc["model_coefficients"] if c["family"] == "ionic_region_relative_permittivity"]
    perm = next(f for f in doc["model_families"] if f["kind"] == "permittivity")
    perm.update({"choice": "solvent-volume-weighting", "normalization": "solvent-normalized",
                 "reference_temperature": {"magnitude": 298.15, "unit": "kelvin"},
                 "reference_pressure": {"magnitude": 1e5, "unit": "pascal"}})
    water = next(c for c in doc["components"] if c["component_id"] == "water")
    water["coefficients"].append({"identity": "water/solvent_molar_volume", "family": "solvent_molar_volume",
                                  "value": {"magnitude": 0.018, "unit": "liter / mole"}})
    return doc


CASES: dict[str, tuple[Any, list[str] | None]] = {
    **{f"{name}/{version}": (f"{name}/{version}", None) for name, versions in ADMITTED.items() for version in versions},
    "carbon-dioxide-ethane": ("gross-sadowski-2001/4", ["carbon-dioxide", "ethane"]),
    "figiel-ethanol": ("figiel-2025-reference-electrolytes/3", [*AQUEOUS, "ethanol"]),
    "refit-without-lithium-magnesium": ("figiel-2025-chloride-mixture-refit/4", AQUEOUS),
    "methanol-hexane": ([("feos-gross-sadowski-2002/1", ["methanol"]), ("gross-sadowski-2001/4", ["hexane"])], None),
    "pathway-weight": (pathway_weight.document(("sym", "single")), None),
    "combining-rule": (cross_association.document(rule=True), None),
    "solvent-volume-weighting": (solvent_volume_weighting_document(), AQUEOUS),
    "mea": (mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 4)), None),
}


@pytest.mark.parametrize("case", CASES)
def test_every_consumed_declaration_reports_its_domains(case: str) -> None:
    """Every mapping cites its own violated domain; exactly the consumed declarations' domains are reported."""
    source, components = CASES[case]
    if isinstance(source, str):
        source = packet(source)
    elif isinstance(source, list):
        source = parameter_document(PACKETS, source, k_ij={("methanol", "hexane"): 0.0})
    document = deepcopy(source)
    plant_probes(document)
    parameters = Parameters.from_mapping(document, components=components)
    reported = {domain for _, domain, _, _ in outside(parameters, 2) if domain.startswith("probe:")}
    assert parameters._source is not None
    entries = [value for values in parameters._source[1] for value in values if "provenance" in value]
    assert entries and probes_in(entries) - reported == set()
    assert reported == consumed_probes(document, parameters.component_ids)


@pytest.mark.parametrize("nested", [False, True])
def test_cation_mixing_refuses_a_citation(nested: bool) -> None:
    doc = packet("figiel-2025-chloride-mixture-refit/4")
    record = doc["cation_mixing"][0]
    (record["coefficients"][0] if nested else record)["provenance"] = {"domain_id": "figiel-298-k-1-bar"}
    with pytest.raises(ParameterError, match="cation_mixing.* keys"):
        Parameters.from_mapping(doc)


@pytest.mark.parametrize("bound,unit", [(1.1, "bar"), (0.11, "megapascal")])
def test_pressure_domain_at_single_point(bound: float, unit: str) -> None:
    doc = packet("figiel-2025-reference-electrolytes/3")
    doc["domains"] = [{"domain_id": "document-pressure", "kind": "reported-conditions",
                       "pressure_min": bound, "pressure_max": bound, "pressure_unit": unit}]
    model = Mixture(Parameters.from_mapping(doc, components=["water", "sodium-cation", "chloride-anion"]))
    x = [0.98, 0.01, 0.01]
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.state(295, P=110000, x=x, phase="liquid").domain_violations is None
    for target, side in ((0, "below"), (math.inf, "above")):
        adjacent = math.nextafter(110000, target)
        (record,) = model.outside_domains(x, T=295, P=adjacent)
        assert (record.variable, record.value, record.bound, record.side) == ("pressure", adjacent, 110000, side)


@pytest.mark.parametrize("override", [None, 0.0])
def test_pair_coefficient_domain(override: float | None) -> None:
    a, b = "carbon-dioxide", "ethane"
    gross = "gross-sadowski-2001/4"
    parameters = Parameters.from_packets(PACKETS, [(gross, [a, b])], k_ij=None if override is None else {(a, b): override})
    stored = [(gross, "carbon-dioxide-ethane-250-270-k", "temperature", 270)]
    assert outside(parameters, 300, 1e5) == (stored if override is None else [])


@pytest.mark.parametrize("document_local", [False, True])
def test_omitted_cation_mixing_domain(document_local: bool) -> None:
    doc = packet("figiel-2025-chloride-mixture-refit/3")
    domains = doc["domains"] if document_local else doc["materialization"][0]["domains"]
    domains.append({"domain_id": "omitted-cation-mixing", "kind": "fit-range",
                    "temperature_max": 295, "temperature_unit": "kelvin"})
    doc["cation_mixing"]["coefficients"][0]["provenance"] = {"domain_id": "omitted-cation-mixing"}
    model = Mixture(Parameters.from_mapping(doc, components=["water", "sodium-cation", "chloride-anion"]))
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.state(298.15, P=1e5, x=[1, 0, 0], phase="liquid").domain_violations is None


@pytest.mark.parametrize("record", ["born", "ethanol-constant", "ethanol-value"])
def test_cited_temperature_pressure_domain(record: str) -> None:
    doc = packet("figiel-2025-reference-electrolytes/3")
    doc["domains"].append({"domain_id": "cited-conditions", "kind": "fit-range",
                           "temperature_max": 295, "temperature_unit": "kelvin",
                           "pressure_max": 0.9, "pressure_unit": "bar"})
    citation = {"domain_id": "cited-conditions"}
    if record == "born":
        born = next(r for r in doc["model_families"] if r["choice"] == "born")
        born["provenance"] = citation
    else:
        constant = next(r["constant"] for r in doc["correlations"]
                        if r["component_id"] == "ethanol" and r["family"] == "relative_permittivity")
        if record == "ethanol-value":
            constant["value"]["evidence"] = [{"original": {"provenance": [citation]}}]
        else:
            constant["provenance"] = citation

    ids = ["water", "sodium-cation", "chloride-anion"]
    for components, x in ((ids, [0.98, 0.01, 0.01]), ([*ids, "ethanol"], [0.97, 0.01, 0.01, 0.01])):
        model = Mixture(Parameters.from_mapping(doc, components=components))
        expected = [("temperature", 295), ("pressure", 90000)] if record == "born" or "ethanol" in components else []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DomainWarning)
            state = model.state(298.15, P=1e5, x=x, phase="liquid")
        assert [(r.variable, r.bound) for r in state.domain_violations or ()] == expected
        assert len(caught) == bool(expected)


def test_document_domain_with_inherited_materialization() -> None:
    source = parameters_json("figiel-2025-chloride-mixture-refit", 3)
    model = Mixture(Parameters.from_json(source))
    water = [float(name == "water") for name in model.component_ids]
    records = model.outside_domains(water, T=300, P=90000)
    document = packet("figiel-2025-chloride-mixture-refit/3")
    assert sorted((r.packet, r.domain_id, r.variable, r.bound, r.side) for r in records) == sorted(
        (document["document_id"], d["domain_id"], *limit) for d in document["domains"] if "temperature_min" in d
        for limit in (("temperature", 298.15, "above"), ("pressure", 100000, "below")))


def test_fixed_density_pressure_domain() -> None:
    doc = packet("gross-2001-propane/3")
    model = Pure(Parameters.from_mapping(doc))
    temperature, density = 300, 1000
    pressure = model.state(temperature, rho=density).pressure
    doc["domains"].append({"domain_id": "pressure-test", "kind": "fit-range",
                           "pressure_min": pressure, "pressure_max": pressure, "pressure_unit": "pascal"})
    model = Pure(Parameters.from_mapping(doc))
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.log_fugacity_terms(temperature, density).domain_violations is None
    with pytest.warns(DomainWarning) as caught:
        action = model.density_actions(temperature, 500, observables=[_core.PropertyObservable.ResidualEnthalpy],
                                       directions=[])
    assert len(caught) == 1 and action.domain_violations is not None
    assert [(r.variable, r.bound, r.side) for r in action.domain_violations] == [("pressure", pressure, "below")]


def test_compiled_saturation_pressure_domain() -> None:
    doc = packet("gross-2001-propane/4")
    doc["domains"].append({"domain_id": "pressure-test", "kind": "fit-range", "pressure_max": 5, "pressure_unit": "bar"})
    model = Pure(Parameters.from_mapping(doc))
    compiled = eq.compile_problem(model, model.saturation(250))
    with warnings.catch_warnings(record=True) as initial_warnings:
        warnings.simplefilter("always")
        initial = compiled.solve_saturation()
    assert initial.success and initial.pressure is not None and initial.pressure < 5e5
    assert not initial_warnings and initial.domain_violations is None

    target = compiled.at_temperature(300)
    with pytest.warns(DomainWarning) as caught:
        result = target.solve_saturation()
    with pytest.warns(DomainWarning) as public_warnings:
        public = eq.solve_equilibrium(model, model.saturation(300))
    assert result.success and public.success
    assert len(caught) == len(public_warnings) == 1
    assert str(caught[0].message) == str(public_warnings[0].message)
    assert result.domain_violations is not None and public.domain_violations is not None
    for violations in (result.domain_violations, public.domain_violations):
        assert [(r.phase, r.variable, r.value, r.side, r.bound) for r in violations] == [
            (0, "pressure", result.pressure, "above", 5e5), (1, "pressure", result.pressure, "above", 5e5)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        with pytest.raises(DomainWarning, match="pressure"):
            target.solve()

    request = eq.SolvedStateActionRequest([eq.SolvedStateObservable(eq.SolvedStateObservableKind.Pressure)],
                                         [eq.SolvedStateActionDirection(1, 0, [0], [])])
    with pytest.raises(ValueError, match="central result does not match the compiled system"):
        eq.solved_state_actions(compiled, result, request)
    with pytest.warns(DomainWarning) as caught:
        actions = eq.solved_state_actions(target, result, request)
    assert len(caught) == 1 and actions.domain_violations is not None
    assert [r.phase for r in actions.domain_violations] == [0, 1]
    assert result.declaration is not None
    fresh = eq.compile_problem(model, result.declaration)
    with pytest.warns(DomainWarning) as fresh_warnings:
        expected = eq.solved_state_actions(fresh, result, request)
    assert len(fresh_warnings) == 1 and str(caught[0].message) == str(fresh_warnings[0].message)
    actual_item, = actions.results
    expected_item, = expected.results
    assert actual_item.status == expected_item.status == eq.SolvedStateActionStatus.Available
    assert actual_item.value == expected_item.value == result.pressure
    assert actual_item.action == expected_item.action
    assert actual_item.action is not None and math.isfinite(actual_item.action)


def test_reference_activity_domains(held_document_wide_model: Mixture) -> None:
    ids = ["water", "sodium-cation", "chloride-anion"]
    model = held_document_wide_model
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        assert model.reference(298.15, 100000, solvent_fractions=[1, 0, 0]).domain_violations is None
        with pytest.raises(DomainWarning, match="temperature"):
            model.reference(300, 90000, solvent_fractions=[1, 0, 0])
    with pytest.warns(DomainWarning) as caught:
        solvent_reference = model.reference(300, 90000, solvent_fractions=[1, 0, 0])
    assert len(caught) == 1 and solvent_reference.domain_violations is not None
    assert {r.variable for r in solvent_reference.domain_violations} == {"temperature", "pressure"}
    with warnings.catch_warnings():
        warnings.simplefilter("error", DomainWarning)
        (refused,) = solvent_reference.henry_constants(solutes=["sodium-cation"])
    assert refused.status == _core.NeutralReferenceStatus.NonNeutralDeclaration and refused.domain_violations is None

    with pytest.warns(DomainWarning) as caught:
        reference = model.reference(300, 90000, solvent_fractions=[1, 0, 0], ions=(ids[1], ids[2]), stoichiometry=(1, 1))
    assert len(caught) == 1 and reference.domain_violations is not None
    assert {r.variable for r in reference.domain_violations} == {"temperature", "pressure"}
    water = 1 / model.parameters.molar_masses[0]
    with pytest.warns(DomainWarning) as caught:
        activity = reference.activity(5)
    assert len(caught) == 1 and activity.domain_violations is not None
    assert {r.variable for r in activity.domain_violations} == {"temperature", "pressure", "solute_molality"}
    with pytest.warns(DomainWarning) as caught:
        solvent = reference.solvent_activity(x=[water / (water + 10), 5 / (water + 10), 5 / (water + 10)])
    assert len(caught) == 1 and solvent.domain_violations is not None
    assert {r.variable for r in solvent.domain_violations} == {"temperature", "pressure", "solute_molality"}


def test_henry_constant_pressure_domain() -> None:
    doc = packet("gross-2001-methane-ethane/3")
    doc["domains"].append({"domain_id": "pressure-test", "kind": "fit-range", "pressure_max": 1, "pressure_unit": "bar"})
    model = Mixture(Parameters.from_mapping(doc, components=["methane", "ethane"]))
    with pytest.warns(DomainWarning) as caught:
        reference = model.reference(200, 1e6, solvent_fractions=[0, 1])
    assert len(caught) == 1
    with pytest.warns(DomainWarning) as caught:
        (henry,) = reference.henry_constants(solutes=["methane"])
    assert len(caught) == 1 and henry.henry_constant_px is not None and henry.domain_violations is not None
    assert [(r.variable, r.value, r.bound) for r in henry.domain_violations] == [("pressure", 1e6, 1e5)]


def test_cation_pair_coordinate_round_trip_preserves_the_other_record() -> None:
    from copy import deepcopy
    from epcsaft import _core
    from epcsaft import regression as reg
    doc = packet("figiel-2025-chloride-mixture-refit/3")
    inherited = deepcopy(doc["cation_mixing"])
    added = deepcopy(inherited)
    added["cations"] = ["sodium-cation", "hydronium-cation"]
    for c in added["coefficients"]:
        c["identity"] = "H-Na/" + c["family"]
        c["value"]["magnitude"] = 0.0
    doc["cation_mixing"] = [inherited, added]  # reverse of canonical pair order
    start = Parameters.from_mapping(doc)
    assert start._document is not None
    coordinate = reg.coordinate(start, [("cation_pair_mixing", ("sodium-cation", "hydronium-cation"), 1)],
                                origin=0, scale=1, bounds=(-1, 1))
    chart = reg.evaluate_coordinates(start, [coordinate], [-0.11], [])
    written = _core.fitted_document(start._document, chart.parameters)
    # Native read/write/read preserves every untargeted coefficient, including the other cation pair.
    target = next(e for e in written.entries if e.identity == "H-Na/cation_pair_mixing")
    assert target.magnitude == -0.11
    before = [(e.identity, e.magnitude) for e in start._document.entries if not e.identity.startswith("H-Na/")]
    after = [(e.identity, e.magnitude) for e in written.entries if not e.identity.startswith("H-Na/")]
    assert before == after
    assert native_document_entries(_core.fitted_document(written, _core.build_parameters(written))) == native_document_entries(written)
    duplicated = _core.fitted_document(start._document, chart.parameters)
    entry = next(e for e in duplicated.entries if e.identity == "H-Na/cation_pair_mixing")
    entry.identity += "/duplicate"
    duplicated.entries = [*duplicated.entries, entry]
    with pytest.raises(ParameterError, match="duplicate H-Na/"):
        _core.build_parameters(duplicated)
    with pytest.raises(ParameterError, match="duplicate cation_mixing pair"):
        Parameters.from_mapping({**doc, "cation_mixing": [added, added]})
    with pytest.raises(ParameterError, match="unknown cation pair"):
        reg.active_parameter(start, "cation_pair_mixing", ("hydronium-cation", "calcium-cation"))


def test_delivered_review_edge_cases(tmp_path: Path) -> None:
    """First supplier wins on shared model_coefficients; unused family/wrapper value fields stay silent."""
    from epcsaft.parameters import document_mapping
    # 1. Shared model_coefficients keep the first packet's bound and compare equal across stamped document_mapping exports.
    a = deepcopy(packet("figiel-2025-reference-electrolytes/3"))
    b = deepcopy(a)
    for doc, limit in ((a, 290.0), (b, 310.0)):
        doc["domains"] = [{"domain_id": "mc-bound", "kind": "fit-range", "temperature_max": limit, "temperature_unit": "kelvin"}]
        for item in doc["model_coefficients"]:
            item["provenance"] = {"domain_id": "mc-bound"}
    for name, doc in (("a/1", a), ("b/1", b)):
        path = tmp_path / name / "parameters" / "parameters.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps(doc))
    k = {("water", "chloride-anion"): 0.0, ("sodium-cation", "chloride-anion"): 0.0}
    merged = parameter_document(tmp_path, [("a/1", ["water", "sodium-cation"]), ("b/1", ["chloride-anion"])], k_ij=k)
    mc_rows = [r for r in outside(Parameters.from_mapping(merged), 300.0) if r[1] == "mc-bound"]
    assert [(r[0], r[3]) for r in mc_rows] == [("a/1", 290.0)]
    # Stamped document_mapping exports compare equal on merge and preserve inherited bounds & suppliers.
    for name in ("sa/1", "sb/1"):
        exported = document_mapping(Parameters.from_mapping(parameter_document(tmp_path, [("a/1" if name == "sa/1" else "b/1", AQUEOUS)])))
        path = tmp_path / name / "parameters" / "parameters.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps(exported))
    reassembled = Parameters.from_packets(tmp_path, [("sa/1", ["water", "sodium-cation"]), ("sb/1", ["chloride-anion"])], k_ij=k)
    assert reassembled.component_ids == tuple(AQUEOUS)
    assert [(r[0], r[3]) for r in outside(reassembled, 300.0) if r[1] == "mc-bound"] == [("a/1", 290.0)]
    saved_propane = document_mapping(Parameters.from_packets(PACKETS, [("gross-2001-propane/4", ["propane"])]))
    (tmp_path / "saved-propane/1/parameters").mkdir(parents=True)
    (tmp_path / "saved-propane/1/parameters/parameters.json").write_text(json.dumps(saved_propane))
    reloaded_propane = Parameters.from_packets(tmp_path, [("saved-propane/1", ["propane"])])
    assert [(r[0], r[1], r[3]) for r in outside(reloaded_propane, 525.0)] == [("gross-2001-propane/4", "propane-fit-range", 523.0)]
    stricter_propane: dict[str, Any] = dict(deepcopy(saved_propane))
    stricter_propane["domains"] = [{"domain_id": "propane-fit-range", "kind": "fit-range", "temperature_max": 500.0, "temperature_unit": "kelvin"}]
    (tmp_path / "stricter-propane/1/parameters").mkdir(parents=True)
    (tmp_path / "stricter-propane/1/parameters/parameters.json").write_text(json.dumps(stricter_propane))
    assert [(r[0], r[1], r[3]) for r in outside(Parameters.from_packets(tmp_path, [("stricter-propane/1", ["propane"])]), 510.0)] == [
        ("stricter-propane/1", "propane-fit-range", 500.0)]
    unknown_propane: dict[str, Any] = dict(deepcopy(saved_propane))
    unknown_propane["domains"] = [{"domain_id": "propane-fit-range", "kind": "unknown"}]
    (tmp_path / "unknown-propane/1/parameters").mkdir(parents=True)
    (tmp_path / "unknown-propane/1/parameters/parameters.json").write_text(json.dumps(unknown_propane))
    assert not outside(Parameters.from_packets(tmp_path, [("unknown-propane/1", ["propane"])]), 525.0)

    # 2. Unused reference_pressure on permittivity: none does not activate a bound or block merging; stamped/default solvent-volume-weighting merges cleanly.
    prop = deepcopy(packet("gross-2001-propane/4"))
    prop["domains"].append({"domain_id": "unused-ref-p", "kind": "fit-range", "temperature_max": 290.0, "temperature_unit": "kelvin"})
    perm = next(f for f in prop["model_families"] if f["kind"] == "permittivity")
    perm["reference_pressure"] = {"magnitude": 1e5, "unit": "pascal", "provenance": {"domain_id": "unused-ref-p"}}
    assert not [r for r in outside(Parameters.from_mapping(prop), 300.0) if r[1] == "unused-ref-p"]
    (tmp_path / "prop-extra/1/parameters").mkdir(parents=True)
    (tmp_path / "prop-extra/1/parameters/parameters.json").write_text(json.dumps(prop))
    (tmp_path / "me-plain/1/parameters").mkdir(parents=True)
    (tmp_path / "me-plain/1/parameters/parameters.json").write_text(json.dumps(packet("gross-2001-methane-ethane/4")))
    assert Parameters.from_packets(tmp_path, [("prop-extra/1", ["propane"]), ("me-plain/1", ["methane"])], k_ij={("propane", "methane"): 0.0}).component_ids == ("propane", "methane")
    for name in ("sva/1", "svb/1"):
        sv = solvent_volume_weighting_document()
        sv_perm = next(f for f in sv["model_families"] if f["kind"] == "permittivity")
        sv_perm["reference_pressure"]["provenance"] = {"domain_id": "figiel-298-k-1-bar", "packet": name}
        if name == "svb/1":
            sv_perm.pop("normalization", None)
        (tmp_path / name / "parameters").mkdir(parents=True)
        (tmp_path / name / "parameters/parameters.json").write_text(json.dumps(sv))
    assert Parameters.from_packets(tmp_path, [("sva/1", ["water", "sodium-cation"]), ("svb/1", ["chloride-anion"])], k_ij=k).component_ids == tuple(AQUEOUS)

    # 3. Stray cited `value` on correlation wrapper or combining-rule edge stays silent.
    fig = deepcopy(packet("figiel-2025-reference-electrolytes/3"))
    fig["domains"].append({"domain_id": "stray-value", "kind": "fit-range", "temperature_max": 290.0, "temperature_unit": "kelvin"})
    eth_corr = next(c for c in fig["correlations"] if c["component_id"] == "ethanol" and c["family"] == "relative_permittivity")
    eth_corr["value"] = {"magnitude": 1.0, "unit": "dimensionless", "provenance": {"domain_id": "stray-value"}}
    assert not [r for r in outside(Parameters.from_mapping(fig, components=[*AQUEOUS, "ethanol"]), 300.0) if r[1] == "stray-value"]
    cr = deepcopy(cross_association.document(rule=True))
    cr["domains"] = [{"domain_id": "stray-edge-val", "kind": "fit-range", "temperature_max": 290.0, "temperature_unit": "kelvin"}]
    next(e for e in cr["topology"]["edges"] if e["source"]["kind"] == "combining-rule")["value"] = {"provenance": {"domain_id": "stray-edge-val"}}
    assert not [r for r in outside(Parameters.from_mapping(cr), 300.0) if r[1] == "stray-edge-val"]


def test_packet_without_manifest_filters_json_only_composition_limit(tmp_path: Path) -> None:
    refit = deepcopy(packet("figiel-2025-chloride-mixture-refit/1"))
    path = tmp_path / "no-manifest/1/parameters/parameters.json"
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(refit))
    no_manifest = Parameters.from_packets(tmp_path, [("no-manifest/1", AQUEOUS)])
    assert not [r for r in Mixture(no_manifest).outside_domains([0.60, 0.20, 0.20], T=298.15) if r.variable == "ion_mole_fraction"]


def native_document_entries(document: _core.ParameterDocument) -> list[tuple[object, ...]]:
    return [(e.identity, e.field, tuple(e.index), e.magnitude, e.unit) for e in document.entries]


def ion_mixing_document() -> dict[str, Any]:
    doc = packet("figiel-2025-chloride-mixture-refit/2")
    old = doc.pop("cation_mixing")
    doc["ion_mixing"] = dict(solvents=[old["solvent"]], ions=old["cations"][::-1], counter_ion=old["anion"],
                             coefficients=old["coefficients"], electrostatic_mixing="none")
    return doc


def test_ion_mixing_legacy_and_declared_slope() -> None:
    from epcsaft import regression as reg

    doc = ion_mixing_document()
    record = doc["ion_mixing"]
    selected = ["water", "lithium-cation", "magnesium-cation", "chloride-anion"]
    x = [.95, .01, .01, .03]

    def state(mapping: dict[str, Any], temperature: float = 298.15) -> Any:
        return Mixture(Parameters.from_mapping(mapping, components=selected)).state(temperature, rho=30000, x=x)

    original = state(packet("figiel-2025-chloride-mixture-refit/2"))
    plain = state(doc)
    assert original.cation_mixing == plain.cation_mixing != 0
    potentials = original.residual_chemical_potential_over_rt
    assert len(potentials) == len(selected) and all(mu is not None and math.isfinite(mu) for mu in potentials)
    assert potentials == plain.residual_chemical_potential_over_rt
    unit = "kilogram ** 0.5 / mole ** 0.5"
    record["electrostatic_mixing"] = "unsymmetrical"
    slope = record["a_phi"] = dict(identity="water/slope", reference_solvent="water",
                                    value=dict(magnitude=.39, unit=unit))
    constant = state(doc)
    assert constant.cation_mixing < plain.cation_mixing and constant.pressure == plain.pressure
    terms: list[dict[str, Any]] = [{"power": 0, "coefficient": {"identity": "slope/0", "value": slope.pop("value")}},
             {"power": 1, "coefficient": {"identity": "slope/1", "value": {"magnitude": .001, "unit": unit + " / kelvin"}}}]
    slope["temperature_law"] = dict(form="polynomial-plus-reciprocal-temperature",
                                     reference_temperature=dict(magnitude=298.15, unit="kelvin"), terms=terms)
    assert state(doc).cation_mixing == constant.cation_mixing
    assert state(doc, 308.15).cation_mixing != constant.cation_mixing
    start = Parameters.from_mapping(doc, components=selected)
    coordinate = reg.coordinate(start, [("temperature_law_coefficient", "slope/0", 1)], origin=0, scale=1, bounds=(.2, .6))
    chart = reg.evaluate_coordinates(start, [coordinate], [.41], [])
    assert start._document is not None
    written = _core.fitted_document(start._document, chart.parameters)
    assert next(e.magnitude for e in written.entries if e.identity == "slope/0") == .41
    terms[1]["coefficient"]["value"]["magnitude"] = -.05
    with pytest.raises(ValueError, match="ion_mixing A_phi"):
        state(doc, 308.15)


@pytest.mark.parametrize(("updates", "reason"), [
    ({"ions": ["lithium-cation", "lithium-cation"]}, "distinct"),
    ({"ions": ["lithium-cation", "chloride-anion"], "counter_ion": "magnesium-cation"}, "participants"),
    ({"counter_ion": "sodium-cation"}, "participants"),
    ({"solvents": []}, "solvents"),
    ({"solvents": ["water", "water"]}, "distinct"),
    ({"solvents": ["water", "sodium-cation"]}, "neutral solvents"),
    ({"electrostatic_mixing": "unknown"}, "electrostatic_mixing"),
    ({"electrostatic_mixing": "unsymmetrical"}, "a_phi"),
    ({"electrostatic_mixing": "unsymmetrical", "a_phi": {"identity": "a", "reference_solvent": "water",
        "value": {"magnitude": .39, "unit": "dimensionless"}}}, "expected kilogram"),
    ({"electrostatic_mixing": "unsymmetrical", "a_phi": {"identity": "a", "reference_solvent": "sodium-cation",
        "value": {"magnitude": .39, "unit": "kilogram ** 0.5 / mole ** 0.5"}}}, "reference solvent"),
])
def test_ion_mixing_admission(updates: dict[str, Any], reason: str) -> None:
    doc = ion_mixing_document()
    doc["ion_mixing"].update(updates)
    with pytest.raises(ValueError, match=reason):
        Mixture(Parameters.from_mapping(doc))


def test_ion_mixing_selection_and_cross_key_duplicate(tmp_path: Path) -> None:
    doc = ion_mixing_document()
    legacy = packet("figiel-2025-chloride-mixture-refit/2")
    write_packet(tmp_path, "legacy/1", legacy)
    write_packet(tmp_path, "explicit/1", doc)
    names = ["water", "magnesium-cation", "lithium-cation", "chloride-anion"]
    with pytest.raises(ParameterError, match="conflicting ion_mixing declarations"):
        parameter_document(tmp_path, [("legacy/1", names), ("explicit/1", names)])
    doc["cation_mixing"] = legacy["cation_mixing"]
    with pytest.raises(ParameterError, match="duplicate ion_mixing pair"):
        Parameters.from_mapping(doc)
    del doc["cation_mixing"]
    with pytest.raises(ParameterError, match="omits"):
        Parameters.from_mapping(doc, components=["water", "magnesium-cation", "lithium-cation"])
    assert Parameters.from_mapping(doc, components=["water", "lithium-cation", "chloride-anion"]).component_ids == (
        "water", "lithium-cation", "chloride-anion")


def sparse_ion_document() -> dict[str, Any]:
    doc = ion_mixing_document()
    record = doc["ion_mixing"]
    record.update(kernel="X", contact="additive", electrostatic_mixing="local",
                  reference_density={"magnitude": 500, "unit": "kilogram / meter ** 3"},
                  reference_packing_fraction={"magnitude": .25, "unit": "dimensionless"})
    pair, triple = record["coefficients"]
    triple["counter_ion"] = record.pop("counter_ion")
    # A manufactured divalent anion with chloride geometry and explicit unlike edges.
    extra = deepcopy(next(c for c in doc["components"] if c["component_id"] == "chloride-anion"))
    extra["component_id"] = "second-anion"
    extra["fixed"]["charge_number"] = {"value": {"magnitude": -2, "unit": "elementary-charge"}}
    for c in extra["coefficients"]:
        c["identity"] = "second-anion/" + c["family"]
    for component in doc["components"]:
        other = component["component_id"]
        if other != "chloride-anion":
            doc["pairs"].append(dict(component_id_a=other, component_id_b="second-anion", coefficients=[
                dict(identity=f"second-anion/{other}", family="k_ij", value=dict(magnitude=0, unit="dimensionless"))]))
    doc["components"].append(extra)
    second = deepcopy(triple)
    second.update(identity="mixing/second", counter_ion=extra["component_id"])
    second["value"]["magnitude"] = -.03
    record["coefficients"] = [second, pair, triple]
    return doc


def test_sparse_ion_coordinates_and_roundtrip(tmp_path: Path) -> None:
    from epcsaft import regression as reg

    doc = sparse_ion_document()
    ids = ["water", "magnesium-cation", "lithium-cation", "second-anion", "chloride-anion"]
    pair = tuple(ids[1:3])
    parameters = Parameters.from_mapping(doc, components=ids)
    assert parameters._document is not None
    with pytest.raises(ParameterError, match="ambiguous"):
        reg.active_parameter(parameters, "cation_triple_mixing", pair)
    with pytest.raises(ParameterError, match="counter-ion"):
        reg.active_parameter(parameters, "cation_triple_mixing", (*pair, "water"))
    with pytest.raises(ParameterError, match="omits"):
        Parameters.from_mapping(doc, components=ids[:-1])
    coordinates = [reg.coordinate(parameters, [("cation_triple_mixing", (*pair, k), 1)],
                                  origin=0, scale=1, bounds=(-1, 1)) for k in ids[3:]]
    chart = reg.evaluate_coordinates(parameters, coordinates, [-.04, .05], [])
    written = _core.fitted_document(parameters._document, chart.parameters)
    assert {e.identity: e.magnitude for e in written.entries if e.field == "ion_triple_mixing"} == {
        "mixing/second": -.04, "mixing/Li-Mg-Cl/psi": .05}
    written.entries = list(reversed(written.entries))
    rebuilt = _core.build_parameters(written)
    assert native_document_entries(_core.fitted_document(written, rebuilt)) == native_document_entries(written)
    for input_doc in (doc, ion_mixing_document(), packet("figiel-2025-chloride-mixture-refit/2")):
        selected = ids if input_doc is doc else [*ids[:3], ids[-1]]
        before = Parameters.from_mapping(input_doc, components=selected)
        path = tmp_path / "mixing.json"
        path.write_text(json.dumps(document_mapping(before)), encoding="utf-8")
        after = Parameters.from_json(path, components=selected)
        assert native(before) == native(after)
    record = doc["ion_mixing"]
    record["coefficients"].pop(0)
    one = Parameters.from_mapping(doc, components=ids)
    assert reg.active_parameter(one, "cation_triple_mixing", pair).indices == [0]
    record["coefficients"].pop()
    zero = Parameters.from_mapping(doc, components=ids)
    with pytest.raises(ParameterError, match="missing"):
        reg.active_parameter(zero, "cation_triple_mixing", pair)
    assert reg.active_parameter(zero, "cation_pair_mixing", pair).indices == [0]


@pytest.mark.parametrize(("key", "value", "reason"), [
    ("kernel", "legacy", "kernel"),
    ("kernel", "L", "additive"),
    ("contact", "unity", "reference_packing_fraction"),
    ("reference_density", {"magnitude": 0, "unit": "kilogram / meter ** 3"}, "reference density"),
    ("reference_density", {"magnitude": 1, "unit": "kelvin"}, "expected kilogram"),
    ("reference_packing_fraction", {"magnitude": .75, "unit": "dimensionless"}, "reference packing"),
    ("electrostatic_mixing", "unsymmetrical", "electrostatic_mixing"),
])
def test_sparse_mixing_admission(key: str, value: Any, reason: str) -> None:
    doc = sparse_ion_document()
    doc["ion_mixing"][key] = value
    with pytest.raises(ValueError, match=reason):
        Mixture(Parameters.from_mapping(doc))


def test_sparse_mixing_topology() -> None:
    doc = sparse_ion_document()
    record = doc["ion_mixing"]
    second, pair, first = record["coefficients"]
    for invalid, reason in [([pair, first, first], "distinct"), ([pair, pair], "one pair"),
                            ([second, first], "one pair"), ([pair, dict(second, counter_ion="calcium-cation")], "counter-ion")]:
        record["coefficients"] = invalid
        with pytest.raises(ValueError, match=reason):
            Mixture(Parameters.from_mapping(doc))


def test_ion_mixing_kernel_selection() -> None:
    doc = ion_mixing_document()
    record = doc["ion_mixing"]
    ids = ["water", "lithium-cation", "magnesium-cation", "chloride-anion"]

    def state() -> Any:
        return Mixture(Parameters.from_mapping(doc, components=ids)).state(298.15, rho=30000, x=[.95, .01, .01, .03])

    legacy = state()
    record["coefficients"][1]["counter_ion"] = record.pop("counter_ion")
    record.update(kernel="L", contact="unity",
                  reference_density={"magnitude": 500, "unit": "kilogram / meter ** 3"})
    plateau = state()
    assert plateau.cation_mixing == pytest.approx(legacy.cation_mixing, rel=1e-10)
    assert plateau.pressure == pytest.approx(legacy.pressure, rel=1e-10)
    record["kernel"] = "X"
    changed = state()
    assert changed.pressure != pytest.approx(legacy.pressure, rel=1e-10)
    record["electrostatic_mixing"] = "local"
    assert state().cation_mixing != pytest.approx(changed.cation_mixing, rel=1e-10)
