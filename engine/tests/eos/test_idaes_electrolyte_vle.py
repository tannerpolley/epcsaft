"""Material flashes with phase-specific component and active-parameter support."""

from pathlib import Path
from typing import Any

import pytest
from idaes.core import EnergyBalanceType, FlowsheetBlock  # type: ignore[import-untyped]
from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
from idaes.core.util.model_statistics import degrees_of_freedom  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
from idaes.models.unit_models import Flash  # type: ignore[import-untyped]
from pyomo.environ import ConcreteModel, value  # type: ignore[import-untyped]
from pyomo.util.check_units import assert_units_consistent  # type: ignore[import-untyped]

from epcsaft import DensityBranch, Mixture, Parameters, _core, equilibrium as eq, regression
from epcsaft.idaes import check_state, property_configuration, solve_with_diagnostics
from tests.eos.test_asl_property_record import BRINE, charged, methane_ethane
from tests.native_inputs import same
from tests.packets import parameters_json

PAIR = ("vapor", "liquid")
PHASES = ("liquid", "vapor")


def brine() -> Mixture:
    # Numerical comparison only. The low pressure lies outside the packet's reported 1 bar domain.
    source = Parameters.from_json(parameters_json("held-cameretti-sadowski-2008", 3), components=BRINE)
    return Mixture(source, active_parameters=[
        regression.active_parameter(source, "dispersion_energy_over_k", j) for j in ("sodium-cation", "water")
    ])


def package(model: Mixture, t: float, p: float, volatile: tuple[str, ...] | None) -> Any:
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(
        model, phases=PHASES, vapor_components=volatile, temperature_ref=t, pressure_ref=1.e5,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (100, t, 400), "pressure": (500, p, 1.e7)},
    ))
    return m


@pytest.mark.parametrize("electrolyte", [True, False], ids=["brine", "neutral"])
def test_flash(electrolyte: bool, evidence: Any, tmp_path: Path) -> None:
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    if electrolyte:
        model, t, p = brine(), 298.15, 3000.
        feed = {"water": .96, "sodium-cation": .02, "chloride-anion": .02}
        volatile = ("water",)
    else:
        model, t, p = methane_ethane(), 150., 1.e5
        feed = {"methane": .5, "ethane": .5}
        volatile = None

    def native(temperature: float) -> tuple[Any, eq.Problem]:
        problem = eq.Problem(T=temperature, P=p, feed=eq.Amounts(feed), phases=[
            eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", support=volatile),
        ])
        result = eq.solve_equilibrium(model, problem)
        assert result.success and result.requested_tolerance_met, result.message
        return result, problem

    reference, problem = native(t)
    stability = _core.stability_measure(eq.compile_problem(model, problem), reference)
    evidence.observe("stability", minimum=stability.value, uncertainty=stability.uncertainty,
                     counts=stability.report.evidence_counts())
    assert stability.available and stability.report.no_descent_in_trial_set, stability.cause
    assert 0 < reference.amounts[1] < 1
    m = package(model, t, p, volatile)
    m.fs.flash = flash = Flash(property_package=m.fs.props, has_pressure_change=False, has_heat_transfer=False,
                               energy_balance_type=EnergyBalanceType.none)
    inlet, outlet = flash.control_volume.properties_in[0], flash.control_volume.properties_out[0]
    inlet.flow_mol.fix(1.)
    inlet.temperature.fix(t)
    inlet.pressure.fix(p)
    outlet.temperature.fix(t)
    for j, x in feed.items():
        inlet.mole_frac_comp[j].fix(x)
    for state in (inlet, outlet):
        # Use the process guide's finest smoothing pair for same-Engine comparisons.
        state.eps_1_vapor_liquid.set_value(1.e-6)
        if electrolyte:
            state.temperature_bubble[PAIR].set_value(298.)
            state.mole_frac_phase_comp["vapor", "water"].set_value(1.)
            for j, x in feed.items():
                state.mole_frac_comp[j].set_value(x)
                state.mole_frac_phase_comp["liquid", j].set_value(x)
                state._mole_frac_tbub[PAIR, j].set_value(float(j == "water"))
        else:
            state.eps_2_vapor_liquid.set_value(5.e-8)
    if not electrolyte:
        flash.initialize()
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    solver.options["tol"] = 1.e-12
    solve_with_diagnostics(solver, m, logfile=tmp_path / "flash.log", endpoints=((outlet, "liquid"), (outlet, "vapor")))
    same(evidence, "temperature", value(outlet.temperature), reference.temperature, 0, 1.e-10)
    same(evidence, "pressure", value(outlet.pressure), reference.pressure, 0, 1.e-10)
    teq = value(outlet._teq[PAIR])
    evidence.observe("temperatures", equilibrium=teq, bubble=value(outlet.temperature_bubble[PAIR]))
    smoothed, _ = native(teq)
    xphase = outlet.mole_frac_phase_comp
    for i, phase in enumerate(PHASES):
        endpoint = check_state(outlet, phase)
        assert endpoint.diagnostics.returned_branch == (DensityBranch.Liquid, DensityBranch.Vapor)[i]
        same(evidence, phase + "-density", endpoint.molar_density, reference.molar_densities[i], 0, 1.e-10)
        for label, result in (("TP", reference), ("smooth", smoothed)):
            same(evidence, label + "-" + phase, value(outlet.phase_frac[phase]), result.amounts[i], 0, 1.e-10)
            for index, name in enumerate(model.component_ids):
                if (phase, name) in outlet.phase_component_set:
                    same(evidence, label + "-" + phase + "-" + name, value(xphase[phase, name]),
                         result.phase_mole_fractions(i)[index], 0, 1.e-10)
                else:
                    assert phase == "vapor" and name in BRINE[1:] and result.phase_mole_fractions(i)[index] == 0.
    assert value(outlet.dens_mol_phase["liquid"]) > value(outlet.dens_mol_phase["vapor"])
    for name, amount in feed.items():
        inventory = sum(value(outlet.flow_mol_phase_comp[phase, name]) for phase in PHASES if (phase, name) in xphase)
        same(evidence, "inventory-" + name, inventory, amount, 0, 1.e-10)
    for name in volatile or model.component_ids:
        same(evidence, "log-fugacity-" + name, value(outlet.equilibrium_constraint[PAIR, name].body), 0., 1.e-10)
    if electrolyte:
        for ion in BRINE[1:]:
            assert ("vapor", ion) not in outlet.phase_component_set and ("vapor", ion) not in xphase
            assert (*PAIR, ion) not in outlet.equilibrium_constraint
        same(evidence, "charge", value(xphase["liquid", BRINE[1]] - xphase["liquid", BRINE[2]]), 0., 1.e-12)


def test_phase_parameter_identity_and_charge_refusal() -> None:
    model = brine()
    m = package(model, 298.15, 3000., ("water",))
    m.fs.states = m.fs.props.build_state_block([0], defined_state=True)
    state = m.fs.states[0]
    state.mole_frac_phase_comp["vapor", "water"].set_value(1.)
    options = m.fs.props.get_phase("vapor").config.equation_of_state_options
    assert options["active_columns"] == (1,)
    density = state.dens_mol_phase["vapor"]
    initial = value(density)
    theta = m.fs.props.epcsaft_active_parameter
    theta[0].set_value(640.)
    assert value(density) == initial
    theta[1].set_value(360.)
    assert value(density) != initial
    assert value(density) == check_state(state, "vapor").molar_density
    for name, amount in zip(BRINE, (.96, .03, .01), strict=True):
        state.mole_frac_comp[name].fix(amount)
    state._mole_frac_tbub[PAIR, "water"].set_value(1.)
    state.temperature_bubble[PAIR].set_value(298.)
    with pytest.raises(RuntimeError, match="non-electroneutral composition"):
        value(state.eq_temperature_bubble[PAIR, "water"].body)


@pytest.mark.parametrize("phases,volatile", [
    (PHASES, None), (PHASES, ("water", "sodium-cation")), (PHASES, ()), (PHASES, ("unknown",)),
    (PHASES, ("water", "water")), (("liquid",), ("water",)), (("vapor",), ("water",)),
])
def test_invalid_support(phases: tuple[str, ...], volatile: tuple[str, ...] | None) -> None:
    with pytest.raises(ValueError, match="vapor_components"):
        property_configuration(charged("NaCl"), phases=phases, vapor_components=volatile,
                               temperature_ref=298.15, pressure_ref=1.e5, state_bounds={})


def test_brine_vle_both_phase_calorics(evidence: Any, tmp_path: Path) -> None:
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    model = charged("NaCl")
    t, p = 298.15, 3000.
    feed = {"water": .96, "sodium-cation": .02, "chloride-anion": .02}
    m = package(model, t, p, ("water",))
    m.fs.flash = flash = Flash(property_package=m.fs.props, has_pressure_change=False, has_heat_transfer=True)
    inlet, outlet = flash.control_volume.properties_in[0], flash.control_volume.properties_out[0]
    inlet.flow_mol.fix(1.)
    inlet.temperature.fix(t)
    inlet.pressure.fix(p)
    outlet.temperature.fix(t)
    for j, x in feed.items():
        inlet.mole_frac_comp[j].fix(x)
    for state in (inlet, outlet):
        state.eps_1_vapor_liquid.set_value(1.e-6)
        state.temperature_bubble[PAIR].set_value(298.)
        state.mole_frac_phase_comp["vapor", "water"].set_value(1.)
        for j, x in feed.items():
            state.mole_frac_comp[j].set_value(x)
            state.mole_frac_phase_comp["liquid", j].set_value(x)
            state._mole_frac_tbub[PAIR, j].set_value(float(j == "water"))
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    solver.options["tol"] = 1.e-12
    solve_with_diagnostics(solver, m, logfile=tmp_path / "brine-caloric-flash.log", endpoints=((outlet, "liquid"), (outlet, "vapor")))
    x_liq = [value(outlet.mole_frac_phase_comp["liquid", j]) for j in model.component_ids]
    native_liquid = model.state(t, P=p, x=x_liq, phase="liquid", derived_properties=True)
    native_vapor = model.state(t, P=p, x=[1., 0., 0.], phase="vapor", derived_properties=True)
    for phase, native_state in (("liquid", native_liquid), ("vapor", native_vapor)):
        for idaes_prop, native_attr in (
            ("enth_mol_phase", "total_enthalpy"),
            ("entr_mol_phase", "total_entropy"),
            ("cp_mol_phase", "total_isobaric_heat_capacity"),
            ("cv_mol_phase", "total_isochoric_heat_capacity"),
            ("gibbs_mol_phase", "total_gibbs"),
        ):
            got = value(getattr(outlet, idaes_prop)[phase])
            want = getattr(native_state, native_attr)
            assert want is not None
            same(evidence, f"brine-{phase}-{idaes_prop}", got, want, 0., 1.e-10)
    # Energy balance closure: Q = H_out - H_in (with identical inlet/outlet T, P and feed, duty is zero).
    same(evidence, "brine-isothermal-flash-duty", value(flash.heat_duty[0]), 0., 1.e-8, 0.)


def test_thermochemistry_getter_returns_independent_copy() -> None:
    from epcsaft import IdealCorrelation, IdealInterval, IdealPolynomial
    from epcsaft.eos import property_asl_record

    model = methane_ethane()
    before_record = property_asl_record(model)
    before_enthalpy = model.state(250., P=1.e5, x=[0.3, 0.7], phase="vapor").total_enthalpy
    assert before_enthalpy is not None
    copied = model._model.thermochemistry
    assert copied is not None
    shifted = IdealInterval(150., 350., True, True, IdealCorrelation(IdealPolynomial([30., 0.], 300., 6000., 50.), 1.e5))
    copied.component_intervals = [[shifted], [shifted]]
    copied.standard_pressure = 2.e5
    assert property_asl_record(model) == before_record
    assert model.state(250., P=1.e5, x=[0.3, 0.7], phase="vapor").total_enthalpy == before_enthalpy


def test_reduced_vapor_pressure_sat_comp_and_pbub_init(evidence: Any) -> None:
    from idaes.models.properties.modular_properties.base.generic_property import _init_Pbub
    from epcsaft.idaes import pure_saturation_pressure
    from epcsaft.idaes._saturation import project_model

    for label, model, t, p, feed, volatile in (
        ("brine", brine(), 298.15, 3000., {"water": .96, "sodium-cation": .02, "chloride-anion": .02}, ("water",)),
        ("methane-only", methane_ethane(), 150., 1.e5, {"methane": .5, "ethane": .5}, ("methane",)),
    ):
        m = package(model, t, p, volatile)
        m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
        sb = m.fs.sb[0]
        sb.flow_mol.fix(1.)
        sb.temperature.fix(t)
        sb.pressure.fix(p)
        for j, x in feed.items():
            sb.mole_frac_comp[j].fix(x)
        comp = volatile[0]
        pure_model, _ = project_model(model, volatile)
        expected_psat = pure_saturation_pressure(pure_model, t).pressure_pa
        assert expected_psat is not None
        got_psat = value(sb.pressure_sat_comp[comp])
        same(evidence, f"reduced-psat-{label}", got_psat, expected_psat, 0., 1.e-10)
        for j in model.component_ids:
            assert (j in sb.pressure_sat_comp) == (j in volatile)
        _ = sb.pressure_bubble[PAIR]
        _init_Pbub(sb)
        same(evidence, f"reduced-pbub-init-{label}", value(sb.pressure_bubble[PAIR]), feed[comp] * expected_psat, 0., 1.e-10)


def test_vapor_only_rejects_solids_and_reference() -> None:
    from tests.eos.test_asl_property_record import halite

    _, _, solid, reference = halite()
    model = methane_ethane()
    with pytest.raises(ValueError, match="liquid phase"):
        property_configuration(model, phases=("vapor",), solids=(solid,),
                               temperature_ref=250., pressure_ref=1.e5, state_bounds={})
    with pytest.raises(ValueError, match="liquid phase"):
        property_configuration(model, phases=("vapor",), solids=(solid,), neutral_reference=reference,
                               temperature_ref=250., pressure_ref=1.e5, state_bounds={})
    with pytest.raises(ValueError, match="liquid phase"):
        property_configuration(model, phases=("vapor",), neutral_reference=reference,
                               temperature_ref=250., pressure_ref=1.e5, state_bounds={})
