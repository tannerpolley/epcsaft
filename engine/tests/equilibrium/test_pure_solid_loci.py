"""Pure-solid boundaries on the native #473 verification inputs, in molar SI."""
from dataclasses import replace
from math import log
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R, EosError, IdealCorrelation, IdealInterval, IdealNASA9,
    MixingStatus, ParameterError, Pure, _core, equilibrium as eq,
)
from tests.equilibrium.test_continuation import mixture
from tests.equilibrium.test_lithium_ice_solid_packets import T_MELT, ice, pure_water
from tests.equilibrium.test_solid_liquid_equilibrium import DH_FUS, P0, T_M, V_SOLID, biphenyl_log_fugacity_coefficient
from tests.native_inputs import parameters

# Manufactured heat capacity difference on the biphenyl packet exercises the sign off reference.
CP = 40.


def fusion(**overrides: Any) -> eq.Solid:
    data: dict[str, Any] = dict(T_m=T_M, P_m=P0, delta_h_m=DH_FUS, delta_cp=CP,
                                molar_volume=V_SOLID, temperature_range=(250., 600.))
    return eq.Solid.from_fusion("s0", **(data | overrides))


def fluid() -> Pure:
    return Pure(parameters(((154.211, 3.8877, 3.8151, 327.42),)))


def test_fusion_identity_and_caloric_separation() -> None:
    solid = fusion()
    law = solid.correlation
    assert law is not None and not solid.calorics
    assert law.a + law.b / T_M == pytest.approx(0., abs=1e-14)
    assert R * (-law.b + law.c * 350.) == pytest.approx(DH_FUS + CP * (350. - T_M), rel=1e-12)
    with pytest.raises(TypeError, match="calorics"):
        fusion(calorics=[])
    calorics = [IdealInterval(200., 600., True, True, IdealCorrelation(IdealNASA9([0., 0., 4.] + [0.] * 6), P0))]
    with pytest.raises(ParameterError, match="calorics"):
        eq.triple_point(fluid(), replace(solid, calorics=calorics))
    with pytest.raises((EosError, ParameterError), match="correlation"):
        eq.triple_point(fluid(), replace(solid, correlation=None, equilibrium_constant=1.))
    with pytest.raises(ParameterError, match="one neutral"):
        eq.triple_point(mixture(), replace(solid, formula={"methane": 1.}))


@pytest.mark.parametrize("invalid", [
    {"T_m": 0.}, {"P_m": float("inf")}, {"delta_h_m": -1.}, {"molar_volume": 0.},
    {"delta_cp": float("nan")}, {"temperature_range": (350., 600.)}, {"delta_cp": 250.}, {"delta_cp": -100.},
])
def test_native_fusion_refusals(invalid: dict[str, Any]) -> None:
    with pytest.raises(ParameterError, match="fusion"):
        fusion(**invalid)


def test_triple_point_and_off_reference_slopes() -> None:
    model, solid = fluid(), fusion()
    tp = eq.triple_point(model, solid)
    assert tp.central.success and len(tp.closures) == 2 and tp.work.evaluations > 0
    assert tp.central.declaration is None
    assert tp.temperature == pytest.approx(342.048524535, rel=1e-10)
    sat = eq.solve_equilibrium(model, model.saturation(tp.temperature))
    assert sat.success and sat.pressure == pytest.approx(tp.pressure, rel=1e-10)
    melt = eq.melting_line(model, solid, tp, options=eq.LineOptions(target=("pressure", 3e7)))
    sub = eq.sublimation_line(model, solid, tp, options=eq.LineOptions(target=("temperature", 330.)))
    assert melt.path.states[0].declaration is None
    assert sub.path.states[0].declaration is None
    for line, transition in ((melt, tp.melting), (sub, tp.sublimation)):
        assert line.end == eq.ContinuationStop.reached_target
        states = line.states
        assert len(states) == len(line.points) >= 3
        assert states[0].pressure == pytest.approx(tp.pressure, rel=1e-10)
        assert line.points[0].transition.delta_h == pytest.approx(transition.delta_h, rel=1e-10)
        for state, point in zip(states[-2:], line.points[-2:], strict=True):
            t, p = state.temperature, state.pressure
            assert t is not None and p is not None and t != T_M
            rho = state.molar_densities[0]
            liquid = model.state(t, P=P0, phase="liquid")
            dh = (model.state(t, rho=rho).residual_enthalpy - liquid.residual_enthalpy
                  + DH_FUS + CP * (t - T_M) - V_SOLID * (p - P0))
            assert point.transition.dp_dt == pytest.approx(dh / (t * (1. / rho - V_SOLID)), rel=1e-8, abs=0.)
            assert point.transition.delta_s == pytest.approx(dh / t, rel=1e-8)
    traced = melt.states[-1]
    assert traced.declaration is None and traced.temperature is not None
    request = eq.Problem(
        T=eq.Free(traced.temperature - 2.), P=3e7, phases=[eq.Phase("L", kind="liquid")],
        feed=eq.Amounts({"s0": 1.}), solids=[replace(solid, amount=eq.Saturated())],
        neutral_reference=eq.NeutralReference(
            solvent="s0", solute_molality_ratios={}, standard_molality_mol_per_kg=1.,
            species_reference={"s0": eq.SpeciesReference.PureLiquid}),
    )
    compiled = eq.compile_problem(model, request)
    with pytest.raises(ValueError, match="no recorded declaration"):
        eq.derivative(model, traced, "Temperature", "pressure_pa")
    with pytest.raises(
        ParameterError,
        match=r"If state\.declaration is available.*separate fixed physical problem with Saturated\(\)",
    ):
        eq.derivative(model, traced, "Temperature", "pressure_pa", compiled=compiled)
    direct = eq.solve_equilibrium(model, request)
    assert direct.success and direct.declaration is not None, direct.message
    assert direct.declaration.solids[0].amount.kind == _core.AmountKind.Saturated
    assert direct.temperature == pytest.approx(traced.temperature, rel=1e-10)
    for system in (None, compiled):
        dt = eq.derivative(model, direct, "Temperature", "pressure_pa", compiled=system)
        assert dt.action == pytest.approx(1. / melt.points[-1].transition.dp_dt, rel=1e-8, abs=0.)
    for selector in (solid.name, 0):
        amount = eq.derivative(model, direct, ("SolidAmount", selector), "pressure_pa")
        assert (amount.value, amount.action) == (0., 0.)
    assert melt.points[-1].stability == eq.LocusStability.Stable
    below = eq.melting_line(model, solid, (T_M, tp.pressure / 2), options=eq.LineOptions(target=("pressure", P0)))
    assert below.points[0].stability == eq.LocusStability.Metastable
    assert below.states[-1].temperature == pytest.approx(T_M, rel=1e-10)


def test_ice_slope_and_pressure_bounds() -> None:
    model, solid = pure_water(), ice(eq.Free())
    options = eq.LineOptions(target=("pressure", 1e6))
    with pytest.raises((ParameterError, EosError)):
        eq.melting_line(model, solid, (T_MELT, P0), options=options)
    lifted = replace(solid, pressure_min_pa=None, pressure_max_pa=None)
    line = eq.melting_line(model, lifted, (T_MELT, P0), options=options)
    assert line.end == eq.ContinuationStop.reached_target and line.points[0].transition.dp_dt < 0.
    t = line.states[-1].temperature
    assert t is not None and t < T_MELT


def test_reference_loss_and_budget_preserve_prefix() -> None:
    model = Pure(parameters(((18., 1., 3.7039, 150.03),)))
    solid = fusion(T_m=130., delta_h_m=1000., delta_cp=0., molar_volume=2e-5, temperature_range=(95., 200.))
    options = eq.LineOptions(target=("pressure", 6e7), work_limits=eq.EquilibriumWorkLimits(attempts=2))
    short = eq.melting_line(model, solid, (130., P0), options=options)
    assert short.end == eq.ContinuationStop.budget_exhausted and short.work.attempts == 2
    assert len(short.states) == 2
    options.work_limits = None
    options.arc.max_retries_per_step = 32
    line = eq.melting_line(model, solid, (130., P0), options=options)
    end = line.end
    assert isinstance(end, eq.ReferenceUnavailable) and end.status == MixingStatus.BranchUnavailable
    assert end.cause == eq.ContinuationStop.step_too_small
    lo, hi = end.bracket
    assert lo == line.states[-1].temperature and lo < 173.0139 < hi


def test_sub_pascal_closure_tracks_solved_density() -> None:
    model = Pure(parameters(((18., 1.9597, 3.5356, 207.19),)))
    t, p, pm, volume = 87.48019017432647, 0.0007837213701088095, 1e4, 4e-5
    solid = fusion(T_m=t, P_m=pm, delta_h_m=1000., delta_cp=0., molar_volume=volume, temperature_range=(80., 100.))
    # Plant a coexistence point via the two native liquid fugacities, as in the native witness test.
    assert solid.correlation is not None
    phi = biphenyl_log_fugacity_coefficient
    solid.correlation.a += (phi(model.state(t, P=p, phase="liquid")) - phi(model.state(t, P=pm, phase="liquid"))
                            + log(p / pm) - volume * (p - pm) / (R * t))
    options = eq.LineOptions(target=("pressure", 1.))
    options.arc.pressure_bounds = (1e-5, 10.)
    line = eq.melting_line(model, solid, (t, p), options=options)
    first = line.points[0].closure
    assert first.density == pytest.approx(line.states[0].molar_densities[0], rel=1e-12)
    c = first.closure
    assert c.target_pressure_pa == pytest.approx(p, rel=1e-8)
    assert c.signed_residual_pa == pytest.approx(c.achieved_pressure_pa - c.target_pressure_pa, abs=1e-15)
    assert not c.requested_tolerance_met
    if c.witness is None:
        assert first.status == eq.ClosureStatus.Unresolved
    else:
        assert first.status == eq.ClosureStatus.PressurePrecisionLimited
        assert first.density in (c.witness.lower_density, c.witness.upper_density)
