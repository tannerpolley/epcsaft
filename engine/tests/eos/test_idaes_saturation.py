"""Pure equilibrium starts for mixture log-fugacity VLE."""

import math
from typing import Any

import pytest
from idaes.core import FlowsheetBlock  # type: ignore[import-untyped]
from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
from idaes.models.unit_models import Flash  # type: ignore[import-untyped]
from pyomo.environ import ConcreteModel, check_optimal_termination, units as u, value  # type: ignore[import-untyped]
from pyomo.util.check_units import assert_units_equivalent  # type: ignore[import-untyped]

from epcsaft import Mixture, Parameters, Pure, equilibrium as eq, regression
from epcsaft.eos import property_asl_record
from epcsaft.idaes import (
    PropertyExternalFunction, PureSaturation, asl_library, property_configuration, pure_saturation_pressure,
    pure_saturation_temperature,
)
from tests.eos.test_asl_property_record import charged
from tests.native_inputs import p3_forms, record, same
from tests.packets import parameters_json


def package(model: Mixture, t: float, p: float) -> Any:
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(
        model, phases=("liquid", "vapor"), temperature_ref=t, pressure_ref=p,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (100, t, 400), "pressure": (1e4, p, 1e7)},
    ))
    return m


def test_pure_pressure_temperature_and_slope(evidence: Any) -> None:
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 4)), thermochemistry=record(p3_forms()["polynomial"]))
    t = 300.
    direct = eq.solve_equilibrium(model, model.saturation(t))
    sat = pure_saturation_pressure(model, t, 2)
    assert direct.success and sat.available, sat.message
    same(evidence, "pressure", sat.pressure_pa, direct.pressure, 0, 1e-10)
    boiling = pure_saturation_temperature(model, sat.pressure_pa, 2)
    assert boiling.available, boiling.message
    same(evidence, "temperature", boiling.temperature_k, t, 0, 1e-10)
    liquid, vapor = direct.molar_densities
    hl, hv = (model.state(t, rho=rho).total_enthalpy for rho in (liquid, vapor))
    assert hl is not None and hv is not None
    same(evidence, "Clapeyron", sat.first_derivative, (hv - hl) / (t * (1 / vapor - 1 / liquid)), 0, 1e-10)
    m = package(model, t, sat.pressure_pa)
    m.fs.states = m.fs.props.build_state_block([0], defined_state=True)
    state = m.fs.states[0]
    c = m.fs.props.get_component(model.component_ids[0])
    method = PureSaturation.pressure_sat_comp.return_expression
    pressure = state.pressure_sat_comp[model.component_ids[0]]
    assert_units_equivalent(pressure, u.Pa)
    assert value(pressure) == sat.pressure_pa
    slope = method(state, c, state.temperature, dT=True)
    assert_units_equivalent(slope, u.Pa/u.K)
    assert value(slope) == sat.first_derivative
    h = .001
    centered = (value(method(state, c, (t+h)*u.K)) - value(method(state, c, (t-h)*u.K))) / (2*h)
    same(evidence, "pressure-slope", value(slope), centered, 0, 1e-7)
    text = property_asl_record(model)
    _, grad, hess = c._psat.evaluate_fgh([sat.pressure_pa, text, "2"])
    assert grad[0] == boiling.first_derivative and hess[0] == boiling.second_derivative
    _, grad, _ = c._psat_slope.evaluate_fgh([t, text, "1"], fgh=1)
    assert grad[0] == sat.second_derivative
    with pytest.raises(RuntimeError, match="third order"):
        c._psat_slope.evaluate_fgh([t, text, "1"])
    for temp in (value(c.temperature_crit), 400.):
        refused = pure_saturation_pressure(model, temp)
        assert not refused.available and refused.message
        with pytest.raises(RuntimeError, match="epcsaft_pure_saturation:"):
            c._psat.evaluate([temp, text, "0"])
    with pytest.raises(ValueError, match="derivative order"):
        pure_saturation_pressure(model, t, 3)
    with pytest.raises(ValueError, match="finite positive"):
        pure_saturation_temperature(model, math.inf)
    assert not pure_saturation_temperature(model, 1.e7).available


def test_charged_saturation_refused() -> None:
    with pytest.raises(ValueError, match="neutral component"):
        pure_saturation_pressure(charged("Born"), 300.)


def test_active_pure_identity() -> None:
    source = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"))
    active = [regression.active_parameter(source, "k_ij", source.component_ids),
              regression.active_parameter(source, "dispersion_energy_over_k", "ethane")]
    model = Mixture(source, active_parameters=active)
    t = 180.
    m = package(model, t, 1.e5)
    m.fs.states = m.fs.props.build_state_block([0], defined_state=True)
    state = m.fs.states[0]
    c = m.fs.props.get_component("ethane")
    m.fs.props.epcsaft_active_parameter[1].set_value(192.)
    expression = PureSaturation.pressure_sat_comp.return_expression(state, c, state.temperature)
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pure_saturation")
    pressure, grad, hess = callback.evaluate_fgh([t, 192., c._saturation_record, "0"])
    assert pressure == value(expression)
    assert math.isfinite(grad[1]) and grad[1] < 0
    _, masked, masked_h = callback._evaluate([t, 192., c._saturation_record, "0"], [False, True, True, True], 2)
    assert masked[0] == grad[0] and masked_h[0] == hess[0]
    assert masked[1] == 0. and masked_h[1:3] == [0., 0.]  # untouched Pyomo buffers
    slope, row, _ = callback.evaluate_fgh([t, 192., c._saturation_record, "1"], fgh=1)
    assert slope == grad[0] and row[:2] == hess[:2]
    assert value(PureSaturation.pressure_sat_comp.dT_expression(state, c, state.temperature)) == slope


def test_flash_initialization(evidence: Any) -> None:
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    t, p = 150., 1.e5
    feed = {"methane": .5, "ethane": .5}
    form = p3_forms()["polynomial"]
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=tuple(feed)),
                    thermochemistry=record(form, form, lower=100., upper=400.))
    m = package(model, t, p)
    m.fs.states = m.fs.props.build_state_block([0], defined_state=True)
    m.fs.flash = flash = Flash(property_package=m.fs.props, has_pressure_change=False)
    for state in (m.fs.states[0], flash.control_volume.properties_in[0]):
        state.flow_mol.fix(1.)
        state.temperature.fix(t)
        state.pressure.fix(p)
        for name, fraction in feed.items():
            state.mole_frac_comp[name].fix(fraction)
    flash.vap_outlet.temperature[0].fix(t)
    m.fs.states.initialize()
    flash.initialize()
    assert check_optimal_termination(solver.solve(m))
    def native_flash(temperature: float) -> Any:
        result = eq.solve_equilibrium(model, eq.Problem(
            T=temperature, P=p, feed=eq.Amounts(feed), phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")],
        ))
        assert result.success and result.requested_tolerance_met, result.message
        return result

    reference = native_flash(t)
    pair = ("vapor", "liquid")
    for label, state in (("state", m.fs.states[0]), ("flash", flash.control_volume.properties_out[0])):
        bubble, dew = value(state.temperature_bubble[pair]), value(state.temperature_dew[pair])
        evidence.observe(label + "-boundaries", bubble_K=bubble, dew_K=dew, equilibrium_K=value(state._teq[pair]))
        assert bubble < t < dew
        same(evidence, label + "-temperature", value(state.temperature), reference.temperature, 0, 1e-10)
        same(evidence, label + "-pressure", value(state.pressure), reference.pressure, 0, 1e-10)
        # Compare the specified TP split and isolate SmoothVLE's shift at the temperature used by its fugacity rows.
        smoothed = native_flash(value(state._teq[pair]))
        for i, phase in enumerate(("liquid", "vapor")):
            same(evidence, label + "-" + phase, value(state.phase_frac[phase]), reference.amounts[i], 0, 1e-7)
            same(evidence, label + "-smooth-" + phase, value(state.phase_frac[phase]), smoothed.amounts[i], 0, 1e-10)
            for j, name in enumerate(feed):
                same(evidence, label + "-" + phase + "-" + name, value(state.mole_frac_phase_comp[phase, name]),
                     reference.phase_mole_fractions(i)[j], 0, 1e-7)
                same(evidence, label + "-smooth-" + phase + "-" + name, value(state.mole_frac_phase_comp[phase, name]),
                     smoothed.phase_mole_fractions(i)[j], 0, 1e-10)
