"""Installed Engine contracts exercised by the amine, column, extraction and PSE clients."""

from __future__ import annotations

import json
import math
import re
from importlib.util import find_spec
from pathlib import Path

import pytest

from epcsaft import (
    ActiveParameter, ConvergenceError, DeclarationError, DensityActionDirection, DensityBranch,
    DensityStructureError, DomainWarning, EosError, GAS_CONSTANT_J_PER_MOL_K as R, IdealCorrelation,
    IdealDIPPR107, IdealInterval, IdealNASA7, IdealNASA9, IdealPolynomial, IdealShomate, Mixture,
    ParameterError, ParameterFamily, Parameters, PressureActionDirection, PropertyActionStatus,
    PropertyObservable, Pure, Stop, ThermochemistryRecord, _core, equilibrium as eq, provenance,
    regression, tolerances,
)
from epcsaft.eos import property_asl_record, solid_calorics
from epcsaft.parameters import parameter_document
from tests.packets import parameters_json

PACKETS = Path(__file__).resolve().parents[2] / "data" / "packets"
BINARY = "gross-2001-methane-ethane/4"
BINARY_JSON = PACKETS / BINARY / "parameters/parameters.json"
SPECIES = ("methane", "ethane")


@pytest.fixture
def ethane() -> Parameters:
    return Parameters.from_json(BINARY_JSON, components=["ethane"])


def test_packet_constructors_preserve_requested_order_and_units() -> None:
    selection = [(BINARY, SPECIES)]
    for parameters in (
        Parameters.from_json(BINARY_JSON, components=SPECIES),
        Parameters.from_mapping(parameter_document(PACKETS, selection), components=SPECIES),
        Parameters.from_packets(PACKETS, selection),
    ):
        assert parameters.component_ids == SPECIES
        assert parameters.molar_masses == pytest.approx([0.016043, 0.030070])
        state = Mixture(parameters).state(250., rho=0.01, x={"ethane": 0.7, "methane": 0.3})
        assert state.pressure == pytest.approx(0.01 * R * 250., rel=1e-5)


def test_native_parameter_document_rebuilds_a_pure_model(ethane: Parameters) -> None:
    doc = _core.ParameterDocument()
    doc.component_ids = ["ethane"]
    doc.base_choice, doc.association_choice = "pc-saft", "none"
    doc.electrolyte_choice, doc.permittivity_choice = "none", "none"
    entries = []
    for field, magnitude, unit in (
        ("molar_mass", 30.07, "gram / mole"), ("charge_number", 0., "elementary-charge"),
        ("segment_count", 1.6069, "dimensionless"), ("sigma_constant", 3.5206, "angstrom"),
        ("dispersion_energy_over_k", 191.42, "kelvin"),
    ):
        entry = _core.ParameterEntry()
        entry.identity, entry.field, entry.index = f"component/ethane/{field}", field, [0]
        entry.magnitude, entry.unit = magnitude, unit
        entries.append(entry)
    doc.entries = entries
    rebuilt = Pure(Parameters(_core.build_parameters(doc), ("ethane",), ()))
    assert rebuilt.state(250., rho=1000.).pressure == pytest.approx(Pure(ethane).state(250., rho=1000.).pressure)


def test_amine_active_dielectric_parameters() -> None:
    path = parameters_json("figiel-2025-chloride-mixture-refit", 4)
    parameters = Parameters.from_json(path, components=["water", "sodium-cation", "chloride-anion"])
    model = Mixture(parameters, active_parameters=[
        ActiveParameter(ParameterFamily.BornCDielectric, [0]),
        ActiveParameter(ParameterFamily.IonicRegionRelativePermittivity, [0]),
    ])
    assert model.active_parameter_values == pytest.approx([1., 8.])


def test_public_errors_and_numerical_policy(ethane: Parameters) -> None:
    assert issubclass(DeclarationError, ParameterError) and issubclass(ParameterError, ValueError)
    assert issubclass(ConvergenceError, EosError) and issubclass(DensityStructureError, EosError)
    assert issubclass(EosError, RuntimeError)
    with pytest.raises(ParameterError):
        Mixture(ethane)
    with pytest.warns(DomainWarning):
        Pure(ethane).state(400., rho=1.)
    assert R == pytest.approx(8.314462618, rel=1e-9)
    policy = {row.name: row for row in tolerances()}["EQUILIBRIUM_ROW_RESIDUAL"]
    assert 0. < policy.value < 1. and policy.source
    assert Stop.converged != Stop.converged_to_floor


@pytest.mark.parametrize("form", [
    IdealPolynomial([30., 0.], 300., 0., 0.),
    IdealShomate([30., 0., 0., 0., 0., 0., 0., 0.], 0.),
    IdealNASA7([30. / R, 0., 0., 0., 0., 0., 0.]),
    IdealNASA9([0., 0., 30. / R, 0., 0., 0., 0., 0., 0.]),
    IdealDIPPR107([30., 0., 500., 0., 300.], 300., 0., 0.),
], ids=["polynomial", "shomate", "nasa7", "nasa9", "dippr107"])
def test_caloric_and_fugacity_actions(ethane: Parameters, form: _core.IdealForm) -> None:
    interval = IdealInterval(200., 350., True, True, IdealCorrelation(form, 1.e5))
    model = Pure(ethane, thermochemistry=ThermochemistryRecord(1.e5, [[interval]]))
    state = model.state(250., P=1.e5, phase="vapor", derived_properties=True)
    assert state.ideal_isobaric_heat_capacity == pytest.approx(30.)
    assert state.log_fugacity_coefficient is not None
    observables = [
        PropertyObservable.LogFugacityCoefficient, PropertyObservable.TotalEnthalpy,
        PropertyObservable.TotalEntropy, PropertyObservable.TotalIsobaricHeatCapacity,
    ]
    expected = [*state.log_fugacity_coefficient, state.total_enthalpy, state.total_entropy, state.total_isobaric_heat_capacity]
    assert all(value is not None and math.isfinite(value) for value in expected)
    pressure = model.pressure_actions(250., 1.e5, phase="vapor", observables=observables,
                                      directions=[PressureActionDirection(temperature=1.)])
    density = model.density_actions(250., state.molar_density, observables=observables[1:],
                                    directions=[DensityActionDirection(temperature=1.)])
    for batch, values in ((pressure, expected), (density, expected[1:])):
        assert [r.status for r in batch.results] == [PropertyActionStatus.Available] * len(values)
        assert [r.value for r in batch.results] == pytest.approx(values)
    # At fixed pressure, dH/dT = Cp and dS/dT = Cp/T.
    assert pressure.results[1].action == pytest.approx(state.total_isobaric_heat_capacity)
    assert state.total_isobaric_heat_capacity is not None
    assert pressure.results[2].action == pytest.approx(state.total_isobaric_heat_capacity / 250.)


def test_reactive_speciation_and_activities() -> None:
    # One water-ionization row in MEA solvent. The supplied ln K tests transport on the EOS basis.
    path = PACKETS / "mea-co2-h2o-nine-species-estimation/3/parameters/parameters.json"
    species = ("water", "monoethanolamine", "hydronium-cation", "hydroxide-anion")
    model = Mixture(Parameters.from_mapping(json.loads(path.read_text(encoding="utf-8")), components=species))
    log_k = -605.348
    reaction = eq.Reaction({"water": -2., "hydronium-cation": 1., "hydroxide-anion": 1.},
                           equilibrium_constant=math.exp(log_k))
    problem = eq.Problem(T=313.15, P=1.e5, phases=[eq.Phase("L", kind="liquid")],
                         feed=eq.Amounts({"water": 8., "monoethanolamine": 1.}), reactions=[reaction])
    solved = eq.solve_equilibrium(model, problem)
    assert solved.success, solved.message
    assert solved.amounts == pytest.approx([9.])
    water, amine, hydronium, hydroxide = solved.phase_mole_fractions(0)
    assert hydronium > 0. and hydroxide == pytest.approx(hydronium)
    assert amine == pytest.approx(1/9) and water + 2 * hydronium == pytest.approx(8/9)
    row, = eq.reaction_activities(model, solved)
    assert (row.phase_index, row.reaction_index, row.basis) == (0, 0, eq.EOS_STANDARD_STATE_ID)
    assert row.log_quotient == pytest.approx(log_k, abs=1.e-8)
    ln_water, _, ln_h, ln_oh = row.species.log_activities
    assert ln_water is not None and ln_h is not None and ln_oh is not None
    assert ln_h + ln_oh - 2 * ln_water == pytest.approx(log_k, abs=1.e-8)


def test_vle_and_direct_native_multistart(ethane: Parameters) -> None:
    model = Pure(ethane)
    problem = model.saturation(200.)
    saturation = eq.solve_equilibrium(model, problem)
    assert saturation.success, saturation.message
    replay = _core.solve_equilibrium_starts(model._model, problem._native(model),
                                          [eq.EquilibriumStart(previous=saturation)], eq.EquilibriumWorkLimits())
    assert replay.selected == 0, replay.causes
    result, = replay.results
    assert result is not None and result.convergence.stop in (Stop.converged, Stop.converged_to_floor)
    liquid, vapor = result.molar_densities
    assert liquid > vapor > 0.
    assert result.pressure == pytest.approx(saturation.pressure)
    assert result.pressure is not None
    for rho in (liquid, vapor):
        assert model.state(200., rho=rho).pressure == pytest.approx(result.pressure)
    log_phi = [model.state(200., rho=rho).log_fugacity_coefficient for rho in (liquid, vapor)]
    assert log_phi[0] is not None and log_phi[1] is not None
    assert log_phi[0][0] is not None and log_phi[1][0] is not None
    assert log_phi[0][0] == pytest.approx(log_phi[1][0])


def test_fit_recovers_ethane_dispersion_energy(ethane: Parameters) -> None:
    observed = Pure(ethane).state(200., P=1.e6, phase="liquid").molar_density
    doc = json.loads(BINARY_JSON.read_text(encoding="utf-8"))
    species = next(c for c in doc["components"] if c["component_id"] == "ethane")
    epsilon = next(c for c in species["coefficients"] if c["family"] == "dispersion_energy_over_k")
    truth = epsilon["value"]["magnitude"]
    epsilon["value"]["magnitude"] = 185.
    start = Parameters.from_mapping(doc, components=["ethane"])
    coordinate = regression.coordinate(start, [("dispersion_energy_over_k", "ethane", 1.)], origin=185., scale=10.)
    row = regression.density(start, 200., 1.e6, {"ethane": 1.}, phase="liquid", observed=observed,
                             form="log_ratio", mass_basis=False)
    result = regression.fit(start, [coordinate], [row], controls=regression.FitControls(
        maximum_iterations=30, maximum_elapsed_time_seconds=30., workers=1))
    assert result.usable and result.status == "converged", result.message
    assert result.final_cost < result.initial_cost
    assert result.physical == pytest.approx([truth])
    assert result.predictions == pytest.approx([observed])


def test_solid_calorics_and_installed_lithium_case() -> None:
    from epcsaft.examples.li_bicarbonate.model import B, C, CL, GAS, H, K, LI, NA, OH, W, case  # type: ignore[import-not-found]

    assert (W, LI, GAS, C, B, H, OH, NA, K, CL) == (
        "water", "lithium-cation", "carbon-dioxide", "carbonate-anion", "bicarbonate-anion",
        "hydronium-cation", "hydroxide-anion", "sodium-cation", "potassium-cation", "chloride-anion",
    )
    model, problem = case(313.15, 101325., nacl=0.1, kcl=0.2)
    assert set(model.component_ids) == {W, LI, GAS, C, B, H, OH, NA, K, CL}
    assert problem.feed.values[CL] == pytest.approx(0.3)
    assert problem.solids[0].formula == {LI: 2., C: 1.}
    interval, = solid_calorics([{"form": "shomate", "coefficients": [20., 0., 0., 0., 0., 0., 0., -10.],
                                 "lower_K": 250., "upper_K": 400.}], source_pressure=101325.)
    assert (interval.lower, interval.upper, interval.correlation.source_pressure) == (250., 400., 101325.)
    shomate = interval.correlation.form
    assert isinstance(shomate, IdealShomate) and shomate.formation_enthalpy == -10000.


def test_lithium_trace_precipitation_at_degenerate_donor_vertex() -> None:
    from epcsaft.examples.li_bicarbonate.model import C, CL, GAS, K, LI, NA, W, case

    model, problem = case(293.15, 5e5, interaction=0.2872902673678629, nacl=0.025, kcl=0.0002,
                          extended_temperature=True)
    li = 2.032214438463
    problem.feed = eq.Amounts({W: 55.508373438188656, LI: li, C: li/2, GAS: 5-li/2, NA: 0.025, K: 0.0002, CL: 0.0252})
    result = eq.solve_equilibrium(model, problem)
    assert result.success, result.message
    assert max(map(abs, result.classified_residuals)) <= 1e-10
    # Pinned ln SI = 5e-9. Check the regression value to 1e-12 of a mole.
    amount, = result.solid_amounts
    assert amount > result.solid_classification_errors[0]
    assert abs(amount - 1.1385e-9) <= 1e-12


def test_provenance_identifies_the_loaded_engine() -> None:
    origin, identity = provenance()
    if isinstance(identity, bool):
        assert isinstance(origin, str) and re.fullmatch("[0-9a-f]{40}", origin)
    else:
        assert origin and re.fullmatch("[0-9a-f]{64}", identity)


@pytest.mark.skipif(find_spec("pyomo") is None, reason="Pyomo is required for the IDAES adapter")
def test_idaes_configuration_endpoint_and_asl_density(ethane: Parameters) -> None:
    from epcsaft.idaes import PropertyExternalFunction, asl_library, check_endpoint, property_configuration

    model = Pure(ethane)
    config = property_configuration(model, phases=("liquid", "vapor"), temperature_ref=200., pressure_ref=1.e5,
                                    state_bounds={})
    assert tuple(config["components"]) == ("ethane",)
    assert config["phases_in_equilibrium"] == [("vapor", "liquid")]
    options = config["phases"]["vapor"]["equation_of_state_options"]
    text = property_asl_record(model)
    assert options["record"] == text
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    endpoint = check_endpoint(model, "vapor", 200., 1.e5, [1.], [])
    assert endpoint.diagnostics.returned_branch == DensityBranch.Vapor
    density = callback.evaluate([200., 1.e5, 1., text, "0", "1"])
    assert density == pytest.approx(model.state(200., P=1.e5, phase="vapor").molar_density)
    assert endpoint.molar_density == pytest.approx(density)


@pytest.mark.skipif(find_spec("pyomo") is None, reason="Pyomo is required for the PyNumero solve")
def test_pynumero_equilibrium_callback_and_solver_diagnostics(tmp_path: Path) -> None:
    import pyomo.environ as pyo  # type: ignore[import-untyped]
    from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
    from epcsaft.idaes import PropertyExternalFunction, asl_library, solve_with_diagnostics
    from epcsaft.pynumero import EquilibriumPyomoNLP

    text = (Path(__file__).parent / "fixtures/asl/equilibrium.v9.txt").read_text(encoding="utf-8")
    # Frozen v9 case: phase-0 water amount and its feed-isobutanol derivative at 0.3 mol.
    expected = 0.24903254738636155
    model = pyo.ConcreteModel()
    model.feed = pyo.Var(initialize=0.3, bounds=(0.28, 0.32))
    model.amount = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_equilibrium_phase_component_amount")
    model.balance = pyo.Constraint(expr=model.amount(298.15, 1.e5, 0.7, model.feed, -0.0071, 257.13, text, "0", "0") == expected)
    model.cost = pyo.Objective(expr=0.)
    nlp = EquilibriumPyomoNLP(model)
    assert nlp.evaluate_constraints() == pytest.approx([0.], abs=1.e-10)
    assert nlp.evaluate_jacobian().data == pytest.approx([0.8424900963910295])
    model.feed.set_value(0.299)
    logfile = tmp_path / "equilibrium.log"
    result = solve_with_diagnostics(get_solver(), model, logfile=logfile)
    assert logfile.stat().st_size > 0
    assert pyo.check_optimal_termination(result)
    assert pyo.value(model.feed) == pytest.approx(0.3)
