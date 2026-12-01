"""Molar targets share the extensive equations and carry the resolved feed's amount in their actions."""

from dataclasses import replace
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, PropertyObservable, Pure, ThermochemistryPacket, equilibrium as eq
from tests.native_inputs import same
from tests.packets import PACKETS


@pytest.fixture(scope="module")
def benzene() -> Pure:
    packet = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    return Pure(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", ["benzene"])]),
                thermochemistry=packet.select(["benzene"]))


def test_benzene_molar_enthalpy(benzene: Pure, evidence: Any) -> None:
    state = benzene.state(450.0, P=3e6, phase="liquid")
    h, cp = state.total_enthalpy, state.total_isobaric_heat_capacity
    assert h is not None and cp is not None
    two_mol = eq.Amounts({"benzene": 2.0})
    problem = eq.Problem(phases=[eq.Phase("L", kind="liquid")], T=eq.Free(440.0), P=3e6,
                         feed=two_mol, enthalpy_j_per_mol=h)
    for name, feed in (
        ("1-mol", eq.Amounts({"benzene": 1.0})), ("2-mol", two_mol),
        ("mass-fractions", eq.MassFractions({"benzene": 1.0})),
    ):
        solved = eq.solve_equilibrium(benzene, replace(problem, feed=feed))
        estimate = eq.equilibrium_numerical_estimates(benzene, solved).temperature
        same(evidence, f"benzene/ph/{name}", solved.temperature, 450.0, atol=0.0, rtol=1e-10,
             temperature_error_estimate_K=estimate.absolute, row_residual=solved.convergence.residual)
        assert solved.success, solved.message

    molar = eq.solve_equilibrium(benzene, problem)
    extensive = eq.solve_equilibrium(benzene, replace(problem, enthalpy_j_per_mol=None, enthalpy_j=2 * h))
    target = eq.SolvedStateActionDirection(0, 0, [0.0], [], enthalpy_j_per_mol=1.0)
    added_feed = eq.SolvedStateActionDirection(0, 0, [1.0], [])
    matching_feed = eq.SolvedStateActionDirection(0, 0, [1.0], [], enthalpy_j=h)
    for name, result, direction, expected in (
        ("molar-target", molar, "enthalpy_j_per_mol", 1.0 / cp),
        ("feed-at-fixed-H", extensive, added_feed, -h / (2 * cp)),
        ("feed-with-matching-H", extensive, matching_feed, 0.0),
        ("feed-at-fixed-h", molar, added_feed, 0.0),
    ):
        action = eq.derivative(benzene, result, "Temperature", direction)
        same(evidence, f"benzene/ph/{name}", action.action, expected,
             atol=1e-12 * abs(h / (2 * cp)) if expected == 0.0 else 0.0, rtol=1e-10,
             temperature_K=action.value, enthalpy_j_per_mol=h, cp_j_per_mol_k=cp)
        assert action.status == eq.SolvedStateActionStatus.Available, action.diagnostic_message

    # At fixed p, T(h) is independent of feed amount. The crossed action detects
    # loss of the second coefficient even when both first actions are correct.
    mixed, = eq.solved_state_actions(
        eq.compile_problem(benzene, problem), molar,
        eq.SolvedStateActionRequest([eq.SolvedStateObservable(eq.SolvedStateObservableKind.Temperature)], [target, added_feed]),
    ).results
    same(evidence, "benzene/ph/molar-target-feed-mixed", mixed.action, 0.0, atol=1e-12 / cp, rtol=0.0)


def test_benzene_fluid_phase_fractions(benzene: Pure, evidence: Any) -> None:
    problem = replace(benzene.saturation(450.0), feed=eq.Amounts({"benzene": 2.0}),
                      phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.25))])
    result = eq.solve_equilibrium(benzene, problem)
    same(evidence, "benzene/fluid-amount", result.fluid_amount_mol, 2.0, atol=0.0, rtol=1e-10)
    assert result.phase_fractions == pytest.approx([0.75, 0.25], abs=0.0, rel=1e-10)
    assert result.success, result.message


def test_feed_composition_without_phases() -> None:
    components = ["methane", "ethane"]
    mixture = Mixture(Parameters.from_packets(PACKETS, [("gross-2001-methane-ethane/3", components)]))
    feed = eq.Amounts({"ethane": 3.0, "methane": 1.0})
    assert eq.feed_composition(mixture, feed) == [0.25, 0.75]


def test_benzene_molar_entropy_and_volume(benzene: Pure, evidence: Any) -> None:
    state = benzene.state(450.0, P=3e6, phase="liquid", derived_properties=True)
    s, u, cp = state.total_entropy, state.total_internal_energy, state.total_isobaric_heat_capacity
    assert s is not None and u is not None and cp is not None
    v = 1.0 / state.molar_density
    base = eq.Problem(phases=[eq.Phase("L", kind="liquid")], T=eq.Free(440.0), P=3e6,
                      feed=eq.Amounts({"benzene": 2.0}))

    ps = eq.solve_equilibrium(benzene, replace(base, entropy_j_per_mol_k=s))
    assert ps.success, ps.message
    ds = eq.derivative(benzene, ps, "Temperature", "entropy_j_per_mol_k")
    same(evidence, "benzene/ps/molar-entropy", ps.temperature, 450.0, atol=0.0, rtol=1e-10)
    same(evidence, "benzene/ps/molar-entropy-action", ds.action, 450.0 / cp, atol=0.0, rtol=1e-10)

    tv = eq.solve_equilibrium(benzene, replace(base, T=450.0, P=eq.Free(), volume_m3_per_mol=v))
    same(evidence, "benzene/tv/molar-volume", tv.pressure, 3e6, atol=0.0, rtol=1e-10)
    assert tv.success, tv.message
    kappa = state.isothermal_compressibility
    assert kappa is not None
    dv = eq.derivative(benzene, tv, "Pressure", "volume_m3_per_mol")
    same(evidence, "benzene/tv/molar-volume-action", dv.action, -1.0 / (kappa * v), atol=0.0, rtol=1e-10)

    uv = eq.solve_equilibrium(benzene, replace(base, P=eq.Free(3e6), volume_m3_per_mol=v, internal_energy_j_per_mol=u))
    same(evidence, "benzene/uv/temperature", uv.temperature, 450.0, atol=0.0, rtol=1e-10)
    same(evidence, "benzene/uv/pressure", uv.pressure, 3e6, atol=0.0, rtol=1e-10)
    assert uv.success, uv.message
    cv = state.total_isochoric_heat_capacity
    assert cv is not None
    du = eq.derivative(benzene, uv, "Temperature", "internal_energy_j_per_mol")
    same(evidence, "benzene/uv/molar-energy-action", du.action, 1.0 / cv, atol=0.0, rtol=1e-10)


def test_benzene_molar_volume_derivatives(benzene: Pure, evidence: Any) -> None:
    state = benzene.state(450.0, P=3e6, phase="liquid", derived_properties=True)
    alpha, kappa = state.isobaric_expansivity, state.isothermal_compressibility
    assert alpha is not None and kappa is not None
    temperature = PropertyObservable.MolarVolumeTemperatureDerivative
    pressure = PropertyObservable.MolarVolumePressureDerivative
    results = benzene.pressure_actions(450.0, 3e6, phase="liquid", observables=[temperature, pressure], directions=[]).results
    same(evidence, "benzene/dv-dT", results[0].value, alpha / state.molar_density, atol=0.0, rtol=1e-10)
    same(evidence, "benzene/dv-dP", results[1].value, -kappa / state.molar_density, atol=0.0, rtol=1e-10)
