"""#466 A1–A5. FeOs 0.10.1, pcsaft(dq_variant="dq35"), Addendum 1
https://github.com/tannerpolley/epcsaft/issues/466#issuecomment-7667170205

reference.csv uses the DipoleQuadrupole residual molar Helmholtz contribution
divided by RT. Multiply mu and Q by sqrt(DEBYE_SQUARED_J_ANGSTROM3 / 1e-19)
for FeOs. For R = 16 F_half / F, t = (1-R)/(1-R/4), A2 = F(1-t), A3 = t A2.
Native properties_multipole_checks compares individual orders and role weights.
"""
import csv
import json
import math
from copy import deepcopy
from itertools import combinations
from pathlib import Path
from typing import Any

import pytest

from epcsaft import DensityActionDirection, Mixture, ParameterError, Parameters, Pure, PropertyActionStatus, PropertyObservable
from epcsaft import VirialParameterStatus, regression
from epcsaft.parameters import parameter_document
from tests.eos.test_dipolar import _document as dipolar
from tests.eos.test_quadrupolar import AVOGADRO, BOLTZMANN, DEBYE, EPS0, _document as quadrupolar
from tests.regression.test_temperature_laws import _law

REFERENCE = Path(__file__).parents[1] / "cases/polar-mixtures/results/reference.csv"
DD, QQ, DQ = "dipole-dipole", "quadrupole-quadrupole", "dipole-quadrupole"
CAP, STRICT = "cap-mixed-at-two", "require-at-most-two"
D = ("D", 1.25, 3.2, 220., 1.5, 0.)
Q = ("Q", 1.75, 3.9, 270., 0., 3.1)
BOTH = ("both", 1., 3.5, 300., 1., 2.)
GROSS = ("carbon-dioxide", "nitrogen")
Species = tuple[str, float, float, float, float, float]


def coefficient(owner: str, family: str, value: float, unit: str = "dimensionless") -> dict[str, Any]:
    return {"identity": f"{owner}/{family}", "family": family, "value": {"magnitude": value, "unit": unit}}


def document(*species: Species) -> dict[str, Any]:
    components = []
    for name, m, sigma, energy, mu, q in species:
        components.append({"component_id": name, "fixed": {
            "molar_mass": {"value": {"magnitude": 40., "unit": "gram / mole"}},
            "charge_number": {"value": {"magnitude": 0, "unit": "elementary-charge"}}},
            "coefficients": [coefficient(name, "segment_count", m), coefficient(name, "segment_diameter", sigma, "angstrom"),
                             coefficient(name, "dispersion_energy_over_k", energy, "kelvin"),
                             coefficient(name, "dipole_moment", mu, "debye"), coefficient(name, "dipole_count", float(mu > 0)),
                             coefficient(name, "quadrupole_moment", q, "debye * angstrom"),
                             coefficient(name, "quadrupole_count", float(q > 0))]})
    return {"schema": "epcsaft.parameters", "schema_version": 1, "components": components,
            "model_families": [{"kind": k, "choice": "pc-saft" if k == "base" else "none"}
                               for k in ("base", "association", "electrolyte", "permittivity")]
            + [{"kind": "polar", "choice": DQ, "dipole_chain_policy": CAP}],
            "pairs": [{"component_id_a": a, "component_id_b": b, "coefficients": [coefficient(a + b, "k_ij", 0.)]}
                      for a, b in combinations([s[0] for s in species], 2)]}


def gross(mu: float) -> dict[str, Any]:
    """Gross (2005) Table A1 with a manufactured nitrogen dipole."""
    doc = quadrupolar(GROSS, True)
    polar = next(f for f in doc["model_families"] if f["kind"] == "polar")
    polar.update(choice=DQ, dipole_chain_policy=STRICT)
    for component in doc["components"]:
        name = component["component_id"]
        nitrogen = name == "nitrogen"
        component["coefficients"] += [coefficient(name, "dipole_moment", mu if nitrogen else 0., "debye"),
                                      coefficient(name, "dipole_count", float(nitrogen))]
    return doc


def modified_binary(qq: float, dq: float) -> dict[str, Any]:
    doc = gross(.30)
    doc["pairs"][0]["coefficients"] = [{"family": "k_ij", **_law("k01")},
                                      coefficient("pair", "k_ij_qq", qq), coefficient("pair", "k_ij_mu_q", dq)]
    return doc


def select(doc: dict[str, Any], choice: str) -> dict[str, Any]:
    out = deepcopy(doc)
    polar = next(f for f in out["model_families"] if f["kind"] == "polar")
    polar["choice"] = choice
    if choice not in (DD, DQ):
        polar.pop("dipole_chain_policy", None)
    for c in out["components"]:
        c["coefficients"] = [r for r in c["coefficients"]
                             if (choice in (DD, DQ) or not r["family"].startswith("dipole_"))
                             and (choice in (QQ, DQ) or not r["family"].startswith("quadrupole_"))]
    return out


def isolated(doc: dict[str, Any], T: float, rho: float, x: list[float]) -> float:
    fluid = Pure if len(x) == 1 else Mixture
    values = [fluid(Parameters.from_mapping(select(doc, choice))).state(T, rho=rho, x=x).residual_helmholtz
              for choice in (DQ, DD, QQ, "none")]
    return values[0] - values[1] - values[2] + values[3]


def test_dq35_orders_and_roles(evidence: Any) -> None:
    with REFERENCE.open() as stream:
        rows = [row for row in csv.DictReader(stream) if row["case"] in ("short", "long", "dual")]
    assert len(rows) == 10
    for row in rows:
        x = list(map(float, row["x"].split()))
        t, rho = float(row["T_K"]), float(row["rho_mol_m3"])
        d = ("D", 3., *D[2:]) if row["case"] == "long" else D
        doc = document(BOTH) if len(x) == 1 else document(*(d, Q, BOTH)[:len(x)])
        full = isolated(doc, t, rho, x)
        evidence.compare(f"dq35/{row['case']}/{x}/{rho}", full, float(row["F"]))
        assert full == pytest.approx(float(row["F"]), rel=1e-10, abs=0), row
        if row["case"] == "long" and rho == 8000:
            # Addendum 1 contrasts only, respectively cap after mixing and uncapped.
            for contrast in (-0.0158719430, -0.0150320903):
                assert abs(full - contrast) > 1e-10 * abs(full)
        ids = [c["component_id"] for c in doc["components"]]
        fluid = Pure if len(x) == 1 else Mixture
        forward = fluid(Parameters.from_mapping(doc)).state(t, rho=rho, x=x)
        reverse = fluid(Parameters.from_mapping(doc, components=ids[::-1])).state(t, rho=rho, x=x[::-1])
        assert reverse.dipolar == pytest.approx(forward.dipolar, rel=1e-10, abs=0)
        # Halving both moments scales pair and triplet differently, resolving the two orders.
        for component in doc["components"]:
            for item in component["coefficients"]:
                if item["family"].endswith("_moment"):
                    item["value"]["magnitude"] /= 2
        a, b = float(row["A2"]) / 16, float(row["A3"]) / 64
        assert isolated(doc, t, rho, x) == pytest.approx(a * a / (a - b), rel=1e-10, abs=0), row


@pytest.mark.parametrize("role", ["dipole", "quadrupole"])
def test_count_and_moment_equivalence(role: str) -> None:
    values = []
    for name, multiplier in (("count", 4.), ("moment", 2.)):
        doc = document(D, Q, BOTH)
        for component in doc["components"]:
            next(c for c in component["coefficients"] if c["family"] == f"{role}_{name}")["value"]["magnitude"] *= multiplier
        values.append(isolated(doc, 330., 8000., [.2, .5, .3]))
    assert values[0] == values[1]
    assert values[0] == pytest.approx(-.06969569682563431 if role == "dipole" else -.08717947660859086, rel=1e-10)


def test_chain_policy_and_legacy_caps() -> None:
    legacy = dipolar(("acetone",), True)
    implicit = Pure(Parameters.from_mapping(legacy)).state(300., rho=13300.).dipolar
    next(f for f in legacy["model_families"] if f["kind"] == "polar")["dipole_chain_policy"] = CAP
    assert Pure(Parameters.from_mapping(legacy)).state(300., rho=13300.).dipolar.hex() == implicit.hex()
    assert implicit == pytest.approx(-1.0058669706645276, rel=1e-12)
    benzene = Pure(Parameters.from_mapping(quadrupolar(("benzene",), True)))
    assert benzene.state(400., rho=9000.).dipolar == pytest.approx(-.12881001685751126, rel=1e-10)
    for m, n in ((3., 1.), (4., 1.), (2., 2.)):
        doc = select(document(("D", m, *D[2:]), ("E", n, 3.9, 270., 1., 0.)), DD)
        p = Parameters.from_mapping(doc)
        model = Mixture(p, active_parameters=[regression.active_parameter(p, "segment_count", "D")])
        if m == 3:
            assert model.state(330., rho=8000., x=[.2, .8]).dipolar == -.045184416098385576
        else:
            v = model.virial_coefficients(330., [.2, .8], parameter_columns=True)
            assert v.parameter_columns[0].status == VirialParameterStatus.DipolarChainCap
    doc = document(("D", 3., *D[2:]), ("Q", 3., *Q[2:]))
    doc["model_families"][-1]["dipole_chain_policy"] = STRICT
    with pytest.raises(ParameterError, match="at most two"):
        Mixture(Parameters.from_mapping(doc))
    doc["components"][0]["coefficients"][-3]["value"]["magnitude"] = 0.
    assert Mixture(Parameters.from_mapping(doc)).state(330., rho=100., x=[.2, .8]).dipolar < 0


@pytest.mark.parametrize("host", [0, 1])
def test_face_insertions_and_replay(host: int) -> None:
    doc = document(D, Q, BOTH)
    model = Mixture(Parameters.from_mapping(doc))
    warm = model.state(330., rho=8000., x=[.2, .5, .3])
    x = [0., 0., 0.]
    x[host] = 1.
    center = model.state(330., rho=8000., x=x)
    assert center.dipolar == Mixture(Parameters.from_mapping(select(doc, (DD, QQ)[host]))).state(330., rho=8000., x=x).dipolar
    for entrant in (1 - host, 2):
        slopes = []
        for h in (1e-4, 5e-5, 2.5e-5):
            z = x.copy()
            z[host], z[entrant] = 1 - h, h
            slopes.append((model.state(330., rho=8000., x=z).residual_helmholtz - center.residual_helmholtz) / h)
        coarse, fine = 2 * slopes[1] - slopes[0], 2 * slopes[2] - slopes[1]
        mu = center.residual_chemical_potential_over_rt
        entering, present = mu[entrant], mu[host]
        assert entering is not None and present is not None
        assert coarse == pytest.approx(fine, rel=1e-7, abs=0)
        assert entering - present == pytest.approx(fine, rel=1e-7, abs=0)
    dx = [.5, .5, .5]
    dx[host] = -1.
    action = model.density_actions(330., 8000., x=x, directions=[DensityActionDirection(0., 0., dx)],
                                   observables=[PropertyObservable.Pressure]).results[0]
    assert action.status == PropertyActionStatus.SupportChange and action.action is None
    assert model.state(330., rho=8000., x=[.2, .5, .3]).residual_helmholtz.hex() == warm.residual_helmholtz.hex()


@pytest.mark.parametrize("choice,roles", [(DD, (D,)), (QQ, (Q,)), ("none", ())])
def test_zero_moment_reductions(choice: str, roles: tuple[Species, ...]) -> None:
    doc = document(D, Q)
    for component in doc["components"]:
        if component["component_id"] not in {r[0] for r in roles}:
            for item in component["coefficients"]:
                if item["family"].endswith("_moment"):
                    item["value"]["magnitude"] = 0.
    both, single = (Mixture(Parameters.from_mapping(select(doc, mode))).state(330., rho=8000., x=[.2, .8])
                    for mode in (DQ, choice))
    assert both.residual_helmholtz.hex() == single.residual_helmholtz.hex()
    assert both.residual_chemical_potential_over_rt == single.residual_chemical_potential_over_rt


def test_real_dq_pole_blocks_density_search() -> None:
    # Addendum 1 D=6, Q=2, eta=0.066 and 0.067 bracket opposite denominator signs.
    factor = 2 * 330 * BOLTZMANN * 4 * math.pi * EPS0 * 1e-30 / DEBYE**2
    doc = document(("pole", 2., 3.5, 330., math.sqrt(6 * factor * 3.5**3), math.sqrt(2 * factor * 3.5**5)))
    diameter = 3.5 * (1 - .12 * math.exp(-3))
    nodes = [eta * 3 / (math.pi * diameter**3 * AVOGADRO * 1e-30) for eta in (.066, .067)]
    scan = Pure(Parameters.from_mapping(doc)).density_diagnostics(330., 1e5, nodes=nodes)
    assert "DQ Pade pole" in scan.stop and not scan.pressure_roots


def test_document_contract() -> None:
    doc = document(D, Q)
    polar = doc["model_families"][-1]
    del polar["dipole_chain_policy"]
    with pytest.raises(ParameterError, match="requires dipole_chain_policy"):
        Parameters.from_mapping(doc)
    for choice in (QQ, "none"):
        polar.update(choice=choice, dipole_chain_policy=CAP)
        with pytest.raises(ParameterError, match="unconsumed dipole_chain_policy"):
            Parameters.from_mapping(doc)
    polar.update(choice=DQ, dipole_chain_policy="cap-each")
    with pytest.raises(ParameterError, match="unknown dipole_chain_policy"):
        Parameters.from_mapping(doc)
    polar["dipole_chain_policy"] = CAP
    electrolyte = next(f for f in doc["model_families"] if f["kind"] == "electrolyte")
    electrolyte.update(choice="msa", ionic_dispersion="all-ion-pairs")
    with pytest.raises(ParameterError, match="neutral residual"):
        Parameters.from_mapping(doc)
    electrolyte.update(choice="none")
    del electrolyte["ionic_dispersion"]
    items = doc["components"][0]["coefficients"]
    for item in items[-4:]:
        items.remove(item)
        with pytest.raises(ParameterError, match="missing"):
            Parameters.from_mapping(doc)
        items.extend([item, item])
        with pytest.raises(ParameterError, match="duplicate"):
            Parameters.from_mapping(doc)
        items.pop()
        unit = item["value"]["unit"]
        item["value"]["unit"] = "kelvin"
        with pytest.raises(ParameterError, match="unit"):
            Parameters.from_mapping(doc)
        item["value"]["unit"] = unit
        value = item.pop("value")
        with pytest.raises(ParameterError, match="constant value"):
            Parameters.from_mapping(doc)
        item["value"] = value
    polar.update(choice=DD)
    with pytest.raises(ParameterError, match="unconsumed"):
        Parameters.from_mapping(doc)


def test_merge_and_dispersion_override(tmp_path: Path) -> None:
    def save(name: str, doc: dict[str, Any]) -> None:
        directory = tmp_path / name / "parameters"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "parameters.json").write_text(json.dumps(doc))

    doc = modified_binary(.08, -.04)
    save("both", doc)
    merged = parameter_document(tmp_path, [("both", GROSS[::-1])], k_ij={GROSS: .02})
    p = Parameters.from_mapping(merged)
    assert p.component_ids == GROSS[::-1]
    assert Mixture(p, active_parameters=[regression.active_parameter(p, k, GROSS)
                   for k in ("k_ij", "k_ij_qq", "k_ij_mu_q")]).active_parameter_values == [.02, .08, -.04]
    first, second = select(document(D), DD), select(document(BOTH), DD)
    del first["model_families"][-1]["dipole_chain_policy"]
    save("a", first)
    save("b", second)
    packets = [("a", ["D"]), ("b", ["both"])]
    Parameters.from_mapping(parameter_document(tmp_path, packets, k_ij={("D", "both"): 0.}))
    second["model_families"][-1]["dipole_chain_policy"] = STRICT
    save("b", second)
    with pytest.raises(ParameterError, match="conflicts"):
        parameter_document(tmp_path, packets)

    # Finding 1: k_ij override must replace dispersion laws/slopes across ALL matching pair records while keeping polar entries.
    polar_pair = {"component_id_a": GROSS[0], "component_id_b": GROSS[1], "coefficients": [
        {"identity": "pair/co2/n2/k_ij_qq", "family": "k_ij_qq", "value": {"magnitude": .08, "unit": "dimensionless"}},
        {"identity": "pair/co2/n2/k_ij_mu_q", "family": "k_ij_mu_q", "value": {"magnitude": -.04, "unit": "dimensionless"}},
    ]}
    disp_slope_pair = {"component_id_a": GROSS[1], "component_id_b": GROSS[0], "coefficients": [
        {"identity": "manufactured/k01", "family": "k_ij", "value": {"magnitude": 0., "unit": "dimensionless"}},
        {"identity": "manufactured/k01/slope", "family": "k_ij_reciprocal_temperature_slope",
         "value": {"magnitude": 25., "unit": "kelvin"},
         "reference_temperature": {"magnitude": 300., "unit": "kelvin"}},
    ]}
    ref_pressure = Mixture(Parameters.from_mapping(merged)).state(330., rho=5000., x=[.5, .5]).pressure
    for order_name, pair_list in (("polar_first", [polar_pair, disp_slope_pair]),
                                  ("disp_first", [disp_slope_pair, polar_pair])):
        split_doc = deepcopy(doc)
        split_doc["pairs"] = deepcopy(pair_list)
        save(order_name, split_doc)
        overridden = parameter_document(tmp_path, [(order_name, GROSS)], k_ij={GROSS: .02})
        p_ov = Parameters.from_mapping(overridden)
        m_ov = Mixture(p_ov, active_parameters=[regression.active_parameter(p_ov, k, GROSS)
                       for k in ("k_ij", "k_ij_qq", "k_ij_mu_q")])
        assert m_ov.active_parameter_values == [.02, .08, -.04]
        assert m_ov.state(330., rho=5000., x=[.5, .5]).pressure == pytest.approx(ref_pressure, rel=1e-12, abs=0)

    # Finding 2: unknown polar pair endpoints must raise ParameterError via both direct mapping and packet selection,
    # while declared-but-unselected endpoints are skipped.
    for fam in ("k_ij_qq", "k_ij_mu_q"):
        bad = deepcopy(doc)
        bad["pairs"].append({"component_id_a": GROSS[0], "component_id_b": "nitrogren", "coefficients": [
            {"identity": f"pair/co2/typo/{fam}", "family": fam, "value": {"magnitude": .4, "unit": "dimensionless"}}]})
        with pytest.raises(ParameterError, match=f"{fam} on unknown pair"):
            Parameters.from_mapping(bad)
        save(f"bad_{fam}", bad)
        with pytest.raises(ParameterError, match=f"{fam} on unknown pair"):
            Parameters.from_packets(tmp_path, [(f"bad_{fam}", GROSS)])
    # Declared-but-unselected component in a 3-component document is cleanly excluded when selecting 2 components.
    three = document(D, Q, BOTH)
    three["pairs"] = [
        {"component_id_a": "D", "component_id_b": "Q", "coefficients": [
            {"identity": "p/dq/k", "family": "k_ij", "value": {"magnitude": 0., "unit": "dimensionless"}}]},
        {"component_id_a": "Q", "component_id_b": "both", "coefficients": [
            {"identity": "p/qb/kqq", "family": "k_ij_qq", "value": {"magnitude": .1, "unit": "dimensionless"}}]},
    ]
    assert Parameters.from_mapping(three, components=["D", "Q"]).component_ids == ("D", "Q")
