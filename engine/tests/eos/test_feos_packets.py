"""FeOs packet source, native admission and coexistence checks (#569, #474)."""
import csv
import importlib.util
import json
import math
import sys
from decimal import Decimal
from typing import Any

import pytest

from epcsaft import Mixture, Parameters
from epcsaft import equilibrium as eq
from epcsaft.eos import ActiveParameter, ParameterError, ParameterFamily
from tests.equilibrium.test_neutral_coexistence import CROSS, fugacity_closure, package_rows, record_solved
from tests.packets import PACKETS

ROOT = PACKETS.parents[1]
BINARY = "feos-gross-sadowski-2002-binary"
SOURCE_RECORDS = {"feos-gross-sadowski-2001": 78, "feos-gross-sadowski-2002": 18, "feos-esper-2023": 1842, "feos-rehner-2023": 7848}


def restricted_data() -> None:
    """Source archives omit the CC BY-NC Esper and Rehner packets; their checks need them restored."""
    if not all((PACKETS / packet / "1/packet.toml").is_file() for packet in ("feos-esper-2023", "feos-rehner-2023")):
        pytest.skip("CC BY-NC Esper/Rehner packets absent; restore them with bash data/tools/restore_feos.sh")


def document(packet: str) -> dict[str, Any]:
    result: dict[str, Any] = json.loads((PACKETS / packet / "1/parameters/parameters.json").read_text())
    return result


def coefficients(component: dict[str, Any]) -> dict[str, float]:
    found = {item["family"]: item["value"]["magnitude"] for item in component["coefficients"]}
    return found | {"molar_mass": component["fixed"]["molar_mass"]["value"]["magnitude"]}


def test_every_source_record_is_admitted_or_refused_once() -> None:
    restricted_data()
    for packet, count in SOURCE_RECORDS.items():
        rows = list(csv.DictReader((PACKETS / packet / "1/sources/record-accounting.csv").open()))
        assert [int(r["source_index"]) for r in rows] == list(range(count))
        assert all(r["disposition"] == "admitted" or r["cause"] for r in rows)
        if packet != "feos-rehner-2023":
            assert len(document(packet)["components"]) == sum(r["disposition"] == "admitted" for r in rows)
    refused = [r for r in csv.DictReader((PACKETS / "feos-rehner-2023/1/sources/record-accounting.csv").open())
               if r["disposition"] == "refused"]
    assert [r["source_index"] for r in refused] == ["863", "872", "885", "898"]  # negative fitted eps^AiBj


def test_gross_2001_values_equal_the_existing_packet_bitwise() -> None:
    spelling = {"n-propylbenzene": "n-propyl-benzene", "propyl ethanoate": "n-propyl-ethanoate",
                "propyl methanoate": "n-propyl-methanoate", "propyl propanoate": "n-propyl-propanoate"}
    old_packet = json.loads((PACKETS / "gross-sadowski-2001/3/parameters/parameters.json").read_text())
    existing = {c["component_id"]: coefficients(c) for c in old_packet["components"]}
    compared = 0
    for component in document("feos-gross-sadowski-2001")["components"]:
        name = component["component_id"]
        old = existing[spelling.get(name, name.replace(" ", "-").replace(",", "-"))]
        for family, magnitude in coefficients(component).items():
            assert magnitude == old[family], (name, family)  # == on floats: bitwise
            compared += 1
    assert compared == 312


def test_gross_2002_equals_table_1_and_declares_its_rules() -> None:
    table = ROOT / "engine/tests/cases/2002-gross/results/tables/table-001/source/table-001.csv"
    rows = [r for r in csv.reader(table.open()) if len(r) > 6 and r[1]][1:]
    packet = document("feos-gross-sadowski-2002")
    components = {c["component_id"]: c for c in packet["components"]}
    self_edges = {e["endpoint_a"]["component_id"]: e for e in packet["topology"]["edges"] if e["source"]["kind"] == "explicit"}
    compared = 0
    for name, mass, m, sigma, epsilon, kappa, energy, *_ in rows:
        found = coefficients(components[name])
        edge = self_edges[name]
        expected = (float(Decimal(mass) / 1000), float(m), float(sigma), float(epsilon), float(kappa), float(energy))
        actual = (found["molar_mass"], found["segment_count"], found["segment_diameter"], found["dispersion_energy_over_k"],
                  edge["volume"]["value"]["magnitude"], edge["energy_over_k"]["value"]["magnitude"])
        assert actual == expected, name
        compared += len(expected)
    assert (len(rows), compared) == (18, 108)
    rules = [e for e in packet["topology"]["edges"] if e["source"]["kind"] == "combining-rule"]
    assert len(rules) == 18 * 17 and {e["source"]["rule_id"] for e in rules} == {"wolbach-sandler"}


def test_gross_2002_binary_admits_every_source_pair_on_its_pure_basis() -> None:
    pure = [document(f"feos-gross-sadowski-{year}") for year in (2001, 2002)]
    by_cas = {c["identifier"]["cas"]: c for basis in pure for c in basis["components"]}
    packet = document(BINARY)
    source = json.loads((PACKETS / BINARY / "1/sources/gross2002_binary.json").read_text())
    assert len(packet["pairs"]) == len(source) == 9
    used: dict[str, dict[str, Any]] = {}
    for row in source:
        a, b = (by_cas[row[end]["cas"]] for end in ("id1", "id2"))
        ids = (a["component_id"], b["component_id"])
        used.update(zip(ids, (a, b), strict=True))
        for order in (ids, ids[::-1]):
            params = Parameters.from_packets(PACKETS, [(f"{BINARY}/1", order)])
            assert params.component_ids == order
            model = Mixture(params, active_parameters=[ActiveParameter(ParameterFamily.Kij, [1, 2])])
            assert model.active_parameter_values == [row["k_ij"]], order
    assert {c["component_id"]: c for c in packet["components"]} == used

    pairs = {frozenset((p["component_id_a"], p["component_id_b"])) for p in packet["pairs"]}
    topology = pure[1]["topology"]
    assert packet["topology"]["sites"] == [s for s in topology["sites"] if s["component_id"] in used]
    expected_edges = []
    for edge in topology["edges"]:
        ends = frozenset(edge[end]["component_id"] for end in ("endpoint_a", "endpoint_b"))
        if (len(ends) == 1 and ends <= used.keys()) or ends in pairs:
            expected_edges.append(edge)
    assert packet["topology"]["edges"] == expected_edges
    with pytest.raises(ParameterError, match=r"missing pair/cyclohexane/ethanol/k_ij"):
        Parameters.from_packets(PACKETS, [(f"{BINARY}/1", ("ethanol", "cyclohexane"))])


def test_gross_2002_binary_shifts_native_ethanol_butane_coexistence(evidence: Any) -> None:
    ids = ("ethanol", "butane")
    feed = eq.MoleFractions(dict.fromkeys(ids, 0.5))
    branches = ("liquid", "vapor")
    bubble = eq.bubble_point(T=373.15, liquid=eq.Phase("L", kind="liquid"), feed=feed)
    bubble.P = eq.Free(1.4e6)
    bubble.row_tolerance = 1e-12
    flash = eq.Problem(T=373.15, P=1e6, feed=feed, row_tolerance=1e-12,
                       phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")])
    reference = [row for row in package_rows(CROSS / "results", "retained-coexistence")
                 if row["id"] == "C2-0.5" and row["package"] == "Clapeyron"]
    pressures, vapor_fractions = [], []
    for k_ij in (None, {ids: 0.0}):
        model = Mixture(Parameters.from_packets(PACKETS, [(f"{BINARY}/1", ids)], k_ij=k_ij))
        for mode, problem in (("bubble", bubble), ("flash", flash)):
            result = eq.solve_equilibrium(model, problem)
            label = f"feos-gross2002-ethanol-butane/{mode}/{'packet' if k_ij is None else 'zero'}"
            evidence.observe(label, pressure_Pa=result.pressure, compositions=result.mole_fractions,
                             densities=result.molar_densities, phase_fractions=result.phase_fractions,
                             residuals=result.residuals, classified_residuals=result.classified_residuals)
            assert result.success and result.requested_tolerance_met, result.message
            assert max(map(abs, result.residuals)) <= 1e-10
            assert max(map(abs, result.classified_residuals)) <= 1e-10
            assert result.molar_densities[0] > result.molar_densities[1]
            fugacity_closure(evidence, label, model, result, branches, 1e-10)
            if mode == "bubble":
                assert result.pressure is not None and result.phase_fractions == [1.0, 0.0]
                if k_ij is None:
                    record_solved(evidence, label, result, branches, reference)
                pressures.append(result.pressure)
            else:
                assert 0.0 < result.phase_fractions[1] < 1.0
                vapor_fractions.append(result.phase_fractions[1])
    # Resolve a percent-scale response, well above the phase-point comparison tolerance.
    assert pressures[0] > 1.01 * pressures[1]
    assert vapor_fractions[0] - vapor_fractions[1] > 0.01


def test_esper_maps_nonpolar_dipolar_self_and_acceptor_only_records() -> None:
    restricted_data()
    packet = document("feos-esper-2023")
    sites: dict[str, list[tuple[str, int]]] = {}
    for site in packet["topology"]["sites"]:
        sites.setdefault(site["component_id"], []).append((site["site_id"], site["multiplicity"]))
    edges = {e["endpoint_a"]["component_id"] for e in packet["topology"]["edges"]}
    components = {c["component_id"]: coefficients(c) for c in packet["components"]}
    assert (components["methane"]["dipole_moment"], components["methane"]["dipole_count"], sites.get("methane")) == (0, 0, None)
    assert components["acetone"]["dipole_count"] == 1 and components["acetone"]["dipole_moment"] > 0
    assert sites["ethanol"] == [("a", 1), ("b", 1)] and "ethanol" in edges
    assert sites["acetaldehyde"] == [("b", 1)] and "acetaldehyde" not in edges
    assert len(edges) == 387 and sum(set(s) == {("b", n) for _, n in s} for s in sites.values()) == 703


def test_rehner_fitted_cross_volume_keeps_the_source_strength() -> None:
    """Rehner 2023 Eq. 17 builds the cross volume on (sigma_i sigma_j)^(3/2); the Engine's direct edge on
    ((sigma_i + sigma_j)/2)^3. First pinned induced row: acetaldehyde (acceptor only) / 2-propen-1-ol."""
    restricted_data()
    packet = document("feos-rehner-2023")
    sigma = {c["component_id"]: coefficients(c)["segment_diameter"] for c in packet["components"]}
    edge = next(e for e in packet["topology"]["edges"]
                if {e["endpoint_a"]["component_id"], e["endpoint_b"]["component_id"]} == {"acetaldehyde", "2-propen-1-ol"})
    assert (edge["endpoint_a"]["component_id"], edge["energy_over_k"]["value"]["magnitude"]) == ("2-propen-1-ol", 2319.833028322245)
    s_a, s_b = sigma["acetaldehyde"], sigma["2-propen-1-ol"]
    engine = edge["volume"]["value"]["magnitude"] * ((s_a + s_b) / 2) ** 3
    assert math.isclose(engine, 0.04087 * (s_a * s_b) ** 1.5, rel_tol=1e-10)


def test_converted_direct_edge_reproduces_the_wolbach_sandler_strength() -> None:
    """The same Eq. 17 strength through a direct edge (converted volume, Eq. 18 energy) and through the rule."""
    packet = document("feos-gross-sadowski-2002")
    ids = ("methanol", "water")
    self_edges = {e["endpoint_a"]["component_id"]: e for e in packet["topology"]["edges"] if e["source"]["kind"] == "explicit"}
    sigma = {c["component_id"]: coefficients(c)["segment_diameter"] for c in packet["components"]}
    k = {c: self_edges[c]["volume"]["value"]["magnitude"] for c in ids}
    e = {c: self_edges[c]["energy_over_k"]["value"]["magnitude"] for c in ids}
    volume = math.sqrt(k[ids[0]] * k[ids[1]]) * (sigma[ids[0]] * sigma[ids[1]]) ** 1.5 / ((sigma[ids[0]] + sigma[ids[1]]) / 2) ** 3
    states = []
    for direct in (False, True):
        mapping = dict(packet, pairs=[{"component_id_a": ids[0], "component_id_b": ids[1], "coefficients": [
            {"identity": "k_ij", "family": "k_ij", "value": {"magnitude": 0.0, "unit": "dimensionless"}}]}])
        edges = [x for x in packet["topology"]["edges"] if x["source"]["kind"] == "explicit"
                 or {x["endpoint_a"]["component_id"], x["endpoint_b"]["component_id"]} == set(ids)]
        if direct:
            edges = [x for x in edges if x["source"]["kind"] == "explicit"] + [{
                "endpoint_a": {"component_id": a, "site_id": "a"}, "endpoint_b": {"component_id": b, "site_id": "b"},
                "energy_over_k": {"identity": f"{a}/{b}/e", "value": {"magnitude": (e[a] + e[b]) / 2, "unit": "kelvin"}},
                "volume": {"identity": f"{a}/{b}/k", "value": {"magnitude": volume, "unit": "dimensionless"}},
                "source": {"kind": "explicit"}} for a, b in (ids, ids[::-1])]
        mapping["topology"] = dict(packet["topology"], edges=edges)
        state = Mixture(Parameters.from_mapping(mapping, components=list(ids))).state(330.0, rho=3.0e4, x=(0.4, 0.6))
        states.append([state.pressure, *state.residual_chemical_potential_over_rt])
    assert all(math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10) for a, b in zip(*states, strict=True))


def test_unsupported_source_terms_refuse() -> None:
    spec = importlib.util.spec_from_file_location("import_feos", ROOT / "data/tools/import_feos.py")
    assert spec is not None and spec.loader is not None
    recipe = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(ROOT / "data/tools"))
    spec.loader.exec_module(recipe)
    record = {"identifier": {"name": "x", "cas": "0"}, "molarweight": Decimal("44.0"), "m": Decimal("2"),
              "sigma": Decimal("3"), "epsilon_k": Decimal("200"), "mu": Decimal("0")}
    with pytest.raises(recipe.Refused, match="unconsumed field q"):  # a planted quadrupole is never dropped
        recipe.pure(record | {"q": Decimal("4.4")}, "planted", "planted", True)
    with pytest.raises(recipe.Refused, match="association parameters without a donor/acceptor pair"):
        recipe.pure(record | {"association_sites": [{"nb": Decimal(1), "kappa_ab": Decimal("0.01")}]}, "planted", "planted", True)
