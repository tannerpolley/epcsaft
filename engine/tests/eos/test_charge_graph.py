"""#603. Manufactured center sequences on the charged-molecule witness."""
from copy import deepcopy
import json
import math
from pathlib import Path
from typing import Any

import pytest

from epcsaft import (
    DensityActionDirection, EosError, Mixture, ParameterError, Parameters, PressureActionDirection,
    PropertyActionStatus, PropertyObservable, Pure, Stop, regression,
)
from epcsaft.equilibrium import Amounts, Phase, Problem, compile_problem
from epcsaft.parameters import document_mapping, parameter_document
from tests.eos.test_charged_molecule_ion import H, HCO3, MDEA, MDEAH, W, composition, document
from tests.packets import PACKETS

T = 313.15
X = composition(.5)
FACE = [0.95, .05, 0., 0., 0.]
WATER = [1., 0., 0., 0., 0.]
SALT = [-2., 0., 1., 1., 0.]


def graph_doc(charges: tuple[int, ...] = (1, -1), *, energy: str = "form-factor-only",
              component: str = MDEA, denominator: int = 1) -> dict[str, Any]:
    doc = document(T)
    centers = [dict(center_id=str(i), row_id=component, charge_numerator=q) for i, q in enumerate(charges)]
    links = [{"from": str(i), "to": str(i + 1), "length": 2.,
              "charged_bond": dict(row_a=component, row_b=component, count=.5)} for i in range(len(charges)-1)]
    chain = dict(component_id=component, charge_denominator=denominator, centers=centers, links=links)
    doc["charge_graph"] = dict(energy=energy, polarization="none", self_energy="none", chains=[chain])
    return doc


def model(doc: dict[str, Any]) -> Mixture:
    return Mixture(Parameters.from_mapping(doc))


def test_neutral_sequences_and_exact_cancellation() -> None:
    block, alternating = (model(graph_doc(q)) for q in ((1, 1, -1, -1), (1, -1, 1, -1)))
    for m, coefficient in ((block, 8.), (alternating, 8./3), (model(graph_doc((1, -1), denominator=3)), 4./27)):
        origin = m.charge_form_factor(0., rho=123., x=X, order=3)
        assert origin.omega == [0, 0, 1, 1, 1]
        assert [row[1] for row in origin.omega_derivatives] == pytest.approx([0, 2*coefficient, 0], abs=0, rel=1e-10)
        assert origin.Q == pytest.approx(123*6.02214076e-7*sum(X[2:]), abs=0, rel=1e-10)
        assert origin.Q_derivatives[1] == pytest.approx(123*6.02214076e-7*X[1]*2*coefficient, abs=0, rel=1e-10)
        small = m.charge_form_factor(1e-10, rho=0., x=X)
        assert small.omega[1] / 1e-20 == pytest.approx(coefficient, rel=1e-10)
        assert small.Q == 0 and not small.Q_derivatives
    assert block.charge_form_factor(.5, rho=1., x=X).omega[1] > alternating.charge_form_factor(.5, rho=1., x=X).omega[1]
    translated = model(graph_doc((0, 1), component=MDEAH, energy="charged-hard-chain"))
    point = model(document(T))
    for k in (0., .3, 4.):
        assert translated.charge_form_factor(k, rho=1., x=X).omega == point.charge_form_factor(k, rho=1., x=X).omega
    assert translated.state(T, rho=20., x=X).hard_chain == point.state(T, rho=20., x=X).hard_chain


def test_round_trip_profile_and_graph_off_preserve_state() -> None:
    doc = graph_doc((1, 2), component=MDEAH, denominator=3)
    chain = doc["charge_graph"]["chains"][0]
    chain["centers"][1]["profile"] = {"kind": "gaussian", "s": .6}
    m = model(doc)
    assert document_mapping(m.parameters)["charge_graph"] == doc["charge_graph"]
    ref = model(document(T))
    for rho in (20., 40000.):
        a, b = m.state(T, rho=rho, x=X), ref.state(T, rho=rho, x=X)
        for key in ("hard_chain", "dispersion", "association", "residual_helmholtz", "pressure", "log_fugacity_coefficient"):
            assert getattr(a, key) == getattr(b, key)
    assert m.charge_form_factor(0., rho=1., x=X).omega[2] == 1
    assert 0 < m.charge_form_factor(1., rho=1., x=X).omega[2] < 1
    doc["charge_graph"]["energy"] = "charged-hard-chain"
    charged = model(doc)
    assert charged.state(T, rho=20., x=X).hard_chain < ref.state(T, rho=20., x=X).hard_chain
    chain["links"][0]["length"] = 4.
    longer = model(doc)
    assert longer.state(T, rho=20., x=X).pressure == charged.state(T, rho=20., x=X).pressure
    assert longer.charge_form_factor(1., rho=1., x=X).omega != charged.charge_form_factor(1., rho=1., x=X).omega
    for family in ("charge_graph.links", "charge_numerator", "segment_count"):
        with pytest.raises(ParameterError, match="#475"):
            regression.active_parameter(charged.parameters, family, MDEAH)


def test_ion_free_support() -> None:
    m, ref = model(graph_doc(energy="charged-hard-chain")), model(document(T))
    salt = DensityActionDirection(composition=SALT)
    neutral = DensityActionDirection(temperature=3., molar_density=8., composition=[-1., 1., 0., 0., 0.])
    for x, directions in ((FACE, [salt]), (WATER, [salt, neutral])):
        result = m.density_actions(T, 20., x=x, observables=[PropertyObservable.Pressure], directions=directions).results[0]
        assert result.status == PropertyActionStatus.IonicInsertion and result.action is None
    for degree in (1, 2, 3):
        a, b = (mix.density_actions(T, 20., x=FACE, observables=[PropertyObservable.Pressure],
                                    directions=[neutral]*degree).results[0] for mix in (m, ref))
        assert a.action is not None and a.action == b.action
    batch = m.pressure_actions(T, 1e5, x=FACE, phase="liquid", observables=[PropertyObservable.CompressibilityFactor],
                               directions=[PressureActionDirection(composition=SALT)])
    assert batch.density_status == PropertyActionStatus.IonicInsertion and not batch.density_action
    with pytest.raises(EosError, match="insertion"):
        m.reference(T, 1e5, solvent_fractions=FACE, ions=(MDEAH, HCO3), stoichiometry=(1, 1))
    assert m.state(T, rho=20., x=X).hard_chain > ref.state(T, rho=20., x=X).hard_chain


def test_ion_free_equilibrium() -> None:
    tolerance = 1e-10
    problem = Problem(row_tolerance=tolerance, phases=[Phase("L", kind="liquid")], T=T, P=1e5,
                      feed=Amounts({W: FACE[0], MDEA: FACE[1]}))
    control = model(graph_doc())
    bonded = model(graph_doc(energy="charged-hard-chain"))
    ref, phase = (compile_problem(m, problem) for m in (control, bonded))
    expected, result = ref.solve(), phase.solve()
    for state in (expected, result):
        assert state.success and state.requested_tolerance_met, state.message
        assert max(map(abs, state.classified_residuals)) <= tolerance
        assert state.molar_densities == pytest.approx([43856.81], abs=.005)
    point = expected.coordinates
    assert result.molar_densities == expected.molar_densities
    assert phase.evaluate(point).values == ref.evaluate(point).values
    assert phase.jacobian(point) == ref.jacobian(point)
    assert phase.objective_gradient(point) == ref.objective_gradient(point)


def test_superancillary_refuses_explicit_charge_graph() -> None:
    doc = parameter_document(PACKETS, [("feos-gross-sadowski-2002/1", [W])])
    graph = graph_doc(component=W)["charge_graph"]
    del graph["chains"][0]["links"][0]["charged_bond"]
    doc["charge_graph"] = graph
    water = Pure(Parameters.from_mapping(doc))
    with pytest.raises(ValueError, match="charge graph"):
        water.build_superancillary(550., 575.)


def test_solvent_basis_and_availability() -> None:
    m = Mixture(Parameters.from_mapping(document(T), components=[MDEA, W, MDEAH, HCO3, H]))
    pure = [0., 1., 0., 0., 0.]
    ref = m.reference(T, 1e5, solvent_fractions=pure)
    x = [.05, .93, .01, .01, 0.]
    result = ref.solvent_activity(x=x)
    phi, oc = result.osmotic_coefficient, result.mole_fraction_osmotic_coefficient
    assert isinstance(phi, float) and isinstance(oc, float) and result.solvent_activity is not None
    assert abs(oc-phi) > .01
    assert oc == pytest.approx(math.log(result.solvent_activity)/math.log(x[1]), rel=1e-10)
    for fractions, reason in ((pure, "OsmoticUndefinedPureSolvent"), ([1e-12, 1-1e-12, 0., 0., 0.], "OsmoticMolalityFloor")):
        limit = ref.solvent_activity(x=fractions)
        assert limit.mole_fraction_osmotic_coefficient == limit.osmotic_coefficient == Stop.converged_to_floor
        assert limit.osmotic_cause == reason
    failed = m.reference(T, 1e5, solvent_fractions=[.5, .5, 0., 0., 0.]).solvent_activity(x=x)
    assert failed.cause and failed.mole_fraction_osmotic_coefficient is failed.osmotic_coefficient is None


def test_admission() -> None:
    doc = graph_doc()
    g = doc["charge_graph"]
    c = g["chains"][0]
    first, second = c["centers"]
    link = c["links"][0]
    for obj, key, invalid in (
        (g, "energy", ["finite-k", "unrecognized"]), (g, "polarization", ["orientation", "dipole"]),
        (g, "self_energy", ["born", "electronic-transfer"]), (g, "chains", [[], [c, c]]),
        (c, "charge_denominator", [0, -1, 2.5, 2**53+1]), (c, "links", [[], [link, link]]),
        (first, "charge_numerator", [0, .5, 2**53+1, True]), (first, "row_id", ["absent", W]),
        (second, "center_id", ["0"]), (link, "from", ["1"]), (link, "to", ["0", "unknown"]),
        (link, "length", [0, -1, math.nan, math.inf]), (link["charged_bond"], "count", [0, -1, 3., math.inf]),
        (link["charged_bond"], "row_a", [W]), (c, "component_id", ["unknown"]),
    ):
        original = obj[key]
        for bad in invalid:
            obj[key] = bad
            with pytest.raises(ValueError):
                Parameters.from_mapping(doc)
        obj[key] = original
    for profile in ("unknown", {"kind": "gaussian", "s": 0}, {"kind": "gaussian", "s": math.inf}):
        first["profile"] = profile
        with pytest.raises(ValueError):
            Parameters.from_mapping(doc)
    del first["profile"]
    with pytest.raises(ValueError):
        Parameters.from_mapping(graph_doc((2**53, 1, -1, -(2**53))))
    excess = graph_doc((1, 1, -1, -1))
    for item in excess["charge_graph"]["chains"][0]["links"]:
        item["charged_bond"]["count"] = 1
    with pytest.raises(ValueError, match="capacity"):
        Parameters.from_mapping(excess)
    with pytest.raises(ValueError, match="complete"):
        Parameters.from_mapping(doc, components=[W, MDEA])
    m = model(deepcopy(doc))
    for k, rho, order, x in ((math.nan, 1., 0, X), (0., -1., 0, X), (0., 1., 4, X), (0., 1., 1, [1.])):
        with pytest.raises(ValueError):
            m.charge_form_factor(k, rho=rho, order=order, x=x)


def test_grouped_screening_and_pair_coverage() -> None:
    """Every unlike parent correction except the excluded like-ion pair is explicit."""
    doc = graph_doc((1, 1), component=MDEAH, denominator=2, energy="charged-hard-chain")
    doc.pop("correlations")
    rows = []
    for species in doc["components"]:
        name = species["component_id"]
        coeff = {item["family"]: item for item in species["coefficients"]}
        m = coeff.pop("segment_count")["value"]["magnitude"]
        sigma = 2.8 if name == W else coeff.pop("segment_diameter")["value"]["magnitude"]
        epsilon = coeff.pop("dispersion_energy_over_k")["value"]["magnitude"]
        rows.append(dict(row_id=name, component_id=name, m=m, sigma_angstrom=sigma, epsilon_over_k=epsilon))
        species["coefficients"] = list(coeff.values())
    pairs = [dict(row_a=item["component_id_a"], row_b=item["component_id_b"],
                  k_ij=item["coefficients"][0]["value"]["magnitude"], l_ij=0.,
                  provenance=dict(source_id="synthetic", locator="same molecular pair"))
             for item in doc.pop("pairs")]
    doc["groups"] = dict(rows=rows, pairs=pairs, bonds=[dict(row_a=MDEAH, row_b=MDEAH, count=2.)],
                         site_rows=[dict(row_id=s["component_id"], component_id=s["component_id"], site_id=s["site_id"])
                                    for s in doc["topology"]["sites"]])
    assert math.isfinite(model(doc).state(T, rho=20., x=X).pressure)
    pairs.append(dict(row_a=MDEAH, row_b=H, k_ij=.1, l_ij=.1))
    with pytest.raises(ValueError, match="excluded group pair"):
        model(doc)
    pairs.pop()
    next(f for f in doc["model_families"] if f["kind"] == "electrolyte")["choice"] = "msa"
    with pytest.raises(ValueError, match="msa_diameter"):
        model(doc)
    for species in doc["components"]:
        for item in species["coefficients"]:
            if item["family"] == "debye_huckel_diameter":
                item["family"] = "msa_diameter"
    assert math.isfinite(model(doc).state(T, rho=20., x=X).pressure)


def test_ideal_gas_and_extra_energy_are_refused() -> None:
    doc = graph_doc(energy="charged-hard-chain")
    doc["charge_graph"]["finite_k"] = "rpa"
    with pytest.raises(ValueError, match="finite-k"):
        model(doc)
    del doc["charge_graph"]["finite_k"]
    doc["components"] = doc["components"][:2]
    for species in doc["components"]:
        species["coefficients"] = []
        species["fixed"]["charge_number"]["value"]["unit"] = "dimensionless"
    doc["model_families"] = [dict(kind=k, choice="ideal-gas" if k == "base" else "none")
                             for k in ("base", "association", "electrolyte", "permittivity")]
    for key in ("pairs", "correlations", "topology"):
        doc.pop(key)
    with pytest.raises(ValueError, match="charge graph requires PC-SAFT"):
        model(doc)


def test_complete_packet_preserves_center_owners(tmp_path: Path) -> None:
    doc = graph_doc()
    folder = tmp_path / "source" / "parameters"
    folder.mkdir(parents=True)
    (folder / "parameters.json").write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(ParameterError, match="complete"):
        parameter_document(tmp_path, [("source", [MDEA, W])])
    merged = parameter_document(tmp_path, [("source", [MDEA, W, MDEAH, HCO3, H])])
    response = model(merged).charge_form_factor(.5, rho=1., x=[X[1], X[0], *X[2:]])
    assert response.omega[0] > 0 and response.omega[1:] == [0, 1, 1, 1]
