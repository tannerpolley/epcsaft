"""Single-phase caloric actions and process balances with explicit test heat capacities."""

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from idaes.core import FlowsheetBlock  # type: ignore[import-untyped]
from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
from idaes.core.util.model_statistics import degrees_of_freedom  # type: ignore[import-untyped]
from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
from idaes.models.unit_models import Compressor, Heater, Turbine  # type: ignore[import-untyped]
from idaes.models.unit_models.pressure_changer import ThermodynamicAssumption  # type: ignore[import-untyped]
from pyomo.environ import ConcreteModel, units as u, value  # type: ignore[import-untyped]
from pyomo.util.check_units import assert_units_consistent, assert_units_equivalent  # type: ignore[import-untyped]

from epcsaft import (
    DensityActionDirection, DensityBranch, Parameters, PressureActionDirection, PropertyObservable as O, Pure, _core,
)
from epcsaft.eos import property_asl_record
from epcsaft.equilibrium import Amounts, Free, Phase, Problem, solve_equilibrium
from epcsaft.idaes import PropertyExternalFunction, asl_library, check_state, property_configuration, solve_with_diagnostics
from tests.eos.test_asl_property_record import STATES, THETA_STAR, methane_ethane, property_fgh
from tests.native_inputs import p3_forms, record
from tests.packets import parameters_json


def propane(thermal: bool = True) -> Pure:
    parameters = Parameters.from_json(parameters_json("gross-2001-propane", 3), components=["propane"])
    return Pure(parameters, thermochemistry=record(p3_forms()["nasa9"], upper=450.) if thermal else None)


def calorics(state: Any) -> list[float]:
    return [state.total_entropy, state.total_isobaric_heat_capacity, state.total_isochoric_heat_capacity, state.total_gibbs]


@pytest.mark.parametrize("case", ["propane", "vapor", "liquid"])
def test_caloric_actions(case: str, evidence: Any) -> None:
    assert _core.caloric_asl_rows() == {
        "molar_entropy": 0, "isobaric_heat_capacity": 1, "isochoric_heat_capacity": 2, "molar_gibbs": 3,
    }
    pure = case == "propane"
    model = propane() if pure else methane_ethane(THETA_STAR)
    phase = "vapor" if pure else case
    T, P = (300., 1e5) if pure else STATES[phase]
    x = [1.] if pure else [.3, .7]
    state = model.state(T, P=P, x=x, phase=phase)
    # Use the original record and move both declared parameters through the callback.
    text = property_asl_record(model if pure else methane_ethane())
    q = np.array([T, P, *(2 * v for v in x), *model.active_parameter_values])
    n = len(q)
    functions = [PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_caloric" + suffix)
                 for suffix in ("", "_first_order")]

    def evaluate(point: Any, first: bool) -> Any:
        rows = [functions[first].evaluate_fgh([*point, text, str(i), "1" if phase == "vapor" else "0"], fgh=2)
                for i in range(4)]
        v, g, h = map(np.asarray, zip(*rows, strict=True))
        return v, g[:, :n], h[:, :n * (n + 1) // 2]

    v, g, h = evaluate(q, False)
    assert v == pytest.approx(calorics(state), rel=1e-10, abs=0.)
    zero = [0.] * len(x)
    t = PressureActionDirection(1., 0., zero)
    rows = [O.TotalEntropy, O.TotalIsobaricHeatCapacity, O.TotalIsochoricHeatCapacity, O.TotalGibbs]
    native = model.pressure_actions(T, P, x=x, phase=phase, observables=rows + [O.TotalEnthalpy], directions=[t])
    assert v == pytest.approx([r.value for r in native.results[:4]], rel=1e-10, abs=0.)
    assert g[:, 0] == pytest.approx([r.action for r in native.results[:4]], rel=1e-10, abs=0.)
    assert v[3] == pytest.approx(state.total_enthalpy - T * v[0], rel=1e-10)
    assert v[1] == pytest.approx(native.results[4].action, rel=1e-10)
    internal = model.density_actions(T, state.molar_density, x=x, observables=[O.TotalInternalEnergy],
                                     directions=[DensityActionDirection(1., 0., zero)])
    assert v[2] == pytest.approx(internal.results[0].action, rel=1e-10)
    # ASL verification criterion from the pressure-property tests, including subtraction roundoff.
    steps = [1e-3, P * 1e-5, *([1e-5] * len(x)), *([] if pure else [1e-5, 1e-3])]
    peak = np.zeros(2)
    for j, step in enumerate(steps):
        shift = np.eye(n)[j] * step
        vp, gp, hp = evaluate(q + shift, True)
        vm, gm, hm = evaluate(q - shift, True)
        assert np.isnan(hp).all() and np.isnan(hm).all()
        column = [min(i, j) + max(i, j) * (max(i, j) + 1) // 2 for i in range(n)]
        for k, (exact, plus, minus, tau) in enumerate(((g[:, j], vp, vm, 1e-6), (h[:, column], gp, gm, 1e-5))):
            error = abs((plus - minus) / (2 * step) - exact)
            limit = tau * abs(exact) + 10 * np.finfo(float).eps * (abs(plus) + abs(minus)) / (2 * step)
            assert np.all(error <= limit), (j, k, error, limit)
            peak[k] = max(peak[k], np.max(error / np.where(limit == 0, 1., limit)))
    evidence.observe("caloric-actions-" + case, values=v.tolist(), maximum_fraction_of_limit=peak.tolist())


@pytest.mark.parametrize("thermal,T,cause", [(False, 300., "MissingThermochemistry"), (True, 460., "OutsideInterval")])
def test_caloric_refusal_is_local(thermal: bool, T: float, cause: str) -> None:
    model = propane(thermal)
    text, q = property_asl_record(model), [T, 1e5, 1.]
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_caloric")
    for i in range(4):
        with pytest.raises(RuntimeError, match="epcsaft_property:" + cause):
            callback.evaluate_fgh([*q, text, str(i), "1"], fgh=2)
    state = model.state(T, P=1e5, phase="vapor")
    assert state.log_fugacity_coefficient is not None
    for row, expected in [(0, state.molar_density), (2, state.log_fugacity_coefficient[0])]:
        v, g, h = property_fgh(text, q, row, 2, "vapor")
        assert v == pytest.approx(expected, rel=1e-10, abs=0.)
        assert np.isfinite(g).all() and np.isfinite(h).all()


def test_caloric_endpoint_masks_temperature() -> None:
    model = methane_ethane()
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_caloric")
    args = [350., 1e6, .3, .7, *model.active_parameter_values, property_asl_record(model), "3", "1"]
    with pytest.raises(RuntimeError, match="thermochemistry interval at T=350 K"):
        callback.evaluate_fgh(args, fgh=1)
    v, g, h = callback.evaluate_fgh(args, fixed=[True, *[False] * (len(args) - 1)], fgh=2)
    assert v == pytest.approx(model.state(350., P=1e6, x=[.3, .7], phase="vapor").total_gibbs, rel=1e-10)
    assert np.isfinite(g[1:6]).all() and g[1] > 0 and np.isfinite(h[2]) and h[2] < 0


@pytest.fixture
def vapor(monkeypatch: pytest.MonkeyPatch) -> Any:
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    solver.options["tol"] = 1e-12  # Resolve the entropy balance before comparing efficiency-adjusted work.
    monkeypatch.setenv("AMPLFUNC", str(asl_library()))
    model = propane()
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(
        model, phases=("vapor",), temperature_ref=300., pressure_ref=1e5,
        state_bounds={"flow_mol": (0., 2., 10.), "temperature": (250., 300., 450.), "pressure": (5e4, 1e5, 1e6)},
    ))
    return model, m, solver


def solve_unit(m: Any, solver: Any, path: Path, pressure: float) -> None:
    unit = m.fs.unit
    unit.inlet.flow_mol.fix(2.)
    unit.inlet.temperature.fix(300.)
    unit.inlet.pressure.fix(pressure)
    unit.inlet.mole_frac_comp[0, "propane"].fix(1.)
    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)
    log = path / "ipopt.log"
    solve_with_diagnostics(solver, m, logfile=log)
    assert "epcsaft_property failure" not in log.read_text()
    assert value(unit.outlet.flow_mol[0]) == pytest.approx(2., rel=1e-10)


@pytest.mark.parametrize("compress", [True, False], ids=["compressor", "turbine"])
@pytest.mark.parametrize("eta", [1., .8])
def test_pressure_changer(vapor: Any, tmp_path: Path, compress: bool, eta: float, evidence: Any) -> None:
    model, m, solver = vapor
    pin, pout = (1e5, 1.4e5) if compress else (1.4e5, 1e5)
    m.fs.unit = (Compressor if compress else Turbine)(
        property_package=m.fs.props, thermodynamic_assumption=ThermodynamicAssumption.isentropic)
    unit = m.fs.unit
    unit.efficiency_isentropic.fix(eta)
    unit.outlet.pressure.fix(pout)
    solve_unit(m, solver, tmp_path, pin)
    inlet, ideal, actual = unit.control_volume.properties_in[0], unit.properties_isentropic[0], unit.control_volume.properties_out[0]
    for block in (inlet, ideal, actual):
        assert check_state(block, "vapor").diagnostics.returned_branch == DensityBranch.Vapor
    start = model.state(300., P=pin, phase="vapor")

    def flash(**spec: Any) -> tuple[float, float]:
        problem = Problem(T=Free(300.), P=pout, feed=Amounts({"propane": 1.}), phases=[Phase("V", kind="vapor")],
                          row_tolerance=1e-11, **spec)
        result = solve_equilibrium(model, problem)
        assert result.success and result.requested_tolerance_met, result.message
        assert result.temperature is not None
        return result.temperature, model.state(result.temperature, P=pout, phase="vapor").total_enthalpy

    t_ps, h_ps = flash(entropy_j_per_k=start.total_entropy)
    dh = (h_ps - start.total_enthalpy) * (1 / eta if compress else eta)
    t_ph, h_ph = flash(enthalpy_j=start.total_enthalpy + dh)
    work = value(unit.work_mechanical[0])
    balance = work - 2 * (value(actual.enth_mol) - value(inlet.enth_mol))
    evidence.observe("pressure-changer", compress=compress, efficiency=eta, temperature_ps=t_ps,
                     temperature_ph=t_ph, isentropic=value(ideal.temperature), outlet=value(actual.temperature),
                     work_w=work, energy_residual_w=balance, entropy_residual=value(ideal.entr_mol) - start.total_entropy)
    assert value(ideal.temperature) == pytest.approx(t_ps, rel=1e-8)
    assert value(ideal.entr_mol) == pytest.approx(start.total_entropy, rel=1e-8)
    assert value(actual.temperature) == pytest.approx(t_ph, rel=1e-8)
    assert value(actual.enth_mol) == pytest.approx(h_ph, rel=1e-8)
    assert work * (1 if compress else -1) > 0
    assert work == pytest.approx(2 * dh, rel=1e-8)
    assert abs(balance) <= 1e-8 * abs(work)


def test_heater(vapor: Any, tmp_path: Path, evidence: Any) -> None:
    model, m, solver = vapor
    m.fs.unit = Heater(property_package=m.fs.props)
    unit = m.fs.unit
    unit.heat_duty.fix(600.)
    solve_unit(m, solver, tmp_path, 1e5)
    inlet, outlet = unit.control_volume.properties_in[0], unit.control_volume.properties_out[0]
    for block in (inlet, outlet):
        assert check_state(block, "vapor").diagnostics.returned_branch == DensityBranch.Vapor
        state = model.state(value(block.temperature), P=value(block.pressure), phase="vapor")
        expressions = [prop["vapor"] for prop in (block.enth_mol_phase, block.entr_mol_phase, block.cp_mol_phase,
                                                   block.cv_mol_phase, block.gibbs_mol_phase)]
        for i, expr in enumerate(expressions):
            assert_units_equivalent(expr, u.J / u.mol if i in (0, 4) else u.J / (u.mol * u.K))
        values = [value(expr) for expr in expressions]
        assert values == pytest.approx([state.total_enthalpy, *calorics(state)], rel=1e-10, abs=0.)
        evidence.observe("heater", temperature=value(block.temperature), properties=values)
    assert 2 * (value(outlet.enth_mol) - value(inlet.enth_mol)) == pytest.approx(600., rel=1e-8)
