"""F11. Restricted supports, signed charge and local pressure at equilibrium."""
from __future__ import annotations

from dataclasses import replace
import math
from typing import Any

import numpy as np
import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, DensityBranch, Mixture, ParameterError, StatePoint, equilibrium as eq
from tests.equilibrium.test_open_specs import A, B, D, H, K, Observable, REFERENCE, W, close, electrolyte, open_case, solve

T, P = 298.15, 5e6
F = 1.602176634e-19 * 6.02214076e23  # 2019 SI exact e N_A, C/mol


def fractions(*n: float) -> list[float]:
    return [v/sum(n) for v in n]


def bath(m: Mixture, sign: int) -> eq.Problem:
    water, salt, ion, carrier = 1/.018, .15, .1, .2
    plus, minus = (salt, salt+carrier) if sign > 0 else (salt+carrier, salt)
    outside = fractions(water, ion, ion, 0.)
    inside = fractions(water, plus-ion, minus-ion, carrier)
    state = m.state(T, P=P, x=outside, phase="liquid")
    volume = (water + 2*ion) * state.molar_volume
    guess = 2*ion*R*T/volume
    return eq.problem_from_mapping(dict(T=T, P=P, feed=dict(basis="amounts", values={W: 2*water, H: plus, A: minus, B: carrier}),
        phases=[dict(name="out", kind="liquid", support=[W, H, A], composition_guess=outside[:3]),
                dict(name="in", kind="liquid", support=[W, H, A, B], composition_guess=inside,
                     confined_carriers=[B], pressure_offset_pa=dict(free=True, guess=guess), volume_m3=volume)]))


def audit(m: Mixture, r: eq.EquilibriumResult) -> tuple[Any, Any]:
    x = np.array(r.mole_fractions).reshape(2, -1)
    rho = np.array(r.molar_densities)
    close(x @ m.parameters.charge_numbers, [0., 0.])
    close(np.array(r.amounts) @ x, r.solved_feed_mol)
    states = [m.state(T, rho=d, x=xs.tolist()) for d, xs in zip(rho, x, strict=True)]
    close([s.pressure for s in states], [p.target_pressure_pa for p in r.phase_pressure_closures])
    mu = np.array([s.residual_chemical_potential_over_rt for s in states], dtype=float)
    concentration = x * rho[:, None]
    shared = (x > 0).all(axis=0)
    delta = np.diff(np.log(concentration[:, shared]) + mu[:, shared], axis=0)[0]
    y = (r.voltage(0, 1) or 0.) * F/(R*T)
    close(delta + np.array(m.parameters.charge_numbers)[shared]*y, np.zeros_like(delta))
    return concentration, mu


@pytest.mark.parametrize("sign", [-1, 1])
def test_asymmetric_donnan(sign: int) -> None:
    m = electrolyte((0, 1, -1, sign), asymmetric=True, kij=0.)
    p = bath(m, sign)
    r = solve(m, p)
    c, mu = audit(m, r)
    assert r.pressure_reference == 0 and r.voltage_references == [0]
    assert r.declaration is not None
    inside = r.declaration.phases[1]
    assert inside.pressure_offset_pa.free and inside.confined_carriers == [3]
    close(r.confined_charge, [0., sign*.2])
    close(r.amounts[1]/r.molar_densities[1], inside.volume_m3)
    rp, rm = mu[0, 1:3] - mu[1, 1:3]
    gamma, delta = math.exp((rp+rm)/2), (rp-rm)/2
    q = sign * c[1, 3]
    psi = r.voltage(0, 1)
    assert psi is not None and abs(delta) > 1e-3
    y = F*psi/(R*T)
    close(y, delta + math.asinh(q/(2*gamma*c[0, 1])))
    assert (y-delta)*sign > 0.
    close(r.electric_potential_difference_v, psi)
    close(eq.solve_equilibrium(m, r.declaration).voltage(1, 0), -psi)
    assert not isinstance(p.phases, eq.Discover)
    swap = solve(m, replace(p, phases=p.phases[::-1]))
    close(swap.voltage(0, 1), -psi)
    assert swap.pressure_reference == 1
    d = D(0., 0., [0., -.1*sign, 0., .1], [])
    action = eq.derivative(m, r, ("PotentialDifference", "in", "out"), d)
    close(action.value, psi)
    [check] = eq.solved_state_difference(eq.compile_problem(m, p), r, [Observable(K.PotentialDifference, 1, 0)], d, 1e-5, 1e-6, 10.)
    assert check.status == "passed", check.cause
    close(action.action, check.exact)
    close(eq.derivative(m, r, ("ConfinedCharge", "in"), d).action, .1*sign)


def osmotic(m: Mixture) -> eq.Problem:
    x = fractions(1., .002, .002, 0.)
    v = 1.004 * m.state(T, P=P, x=x, phase="liquid").molar_volume
    return eq.Problem(T=T, P=P, feed=eq.Amounts({W: 2., H: .002, A: .002}), phases=[
        eq.Phase("water", kind="liquid", support=[W], composition_guess=[1.]),
        eq.Phase("salt", kind="liquid", support=[W, H, A], composition_guess=x[:3], pressure_offset_pa=eq.Free(2e5), volume_m3=v)])


def test_osmotic_replay_and_refusals() -> None:
    m = electrolyte(kij=0.)
    p = osmotic(m)
    assert not isinstance(p.phases, eq.Discover)
    left, right = p.phases
    r = solve(m, p)
    audit(m, r)
    assert r.voltage(0, 1) is None and r.electric_potential_difference_v is None
    pi = r.relative_pressure_pa(1)
    assert pi > 0.
    close(r.amounts[1]/r.molar_densities[1], right.volume_m3)
    replay = solve(m, replace(p, phases=[left, replace(right, volume_m3=None, pressure_offset_pa=pi)]))
    close(replay.amounts, r.amounts)
    close(replay.mole_fractions, r.mole_fractions)
    close(replay.phase_pressures, [P, P+pi])
    for invalid in [replace(right, volume_m3=None), replace(right, pressure_offset_pa=0.),
                    replace(right, pressure_offset_pa=-P, volume_m3=None),
                    replace(right, confined_carriers=[W]), replace(right, support=None, confined_carriers=[H])]:
        with pytest.raises(ParameterError):
            eq.compile_problem(m, replace(p, phases=[left, invalid]))


def confined(m: Mixture, rigid: bool) -> eq.Problem:
    x = fractions(0., .06, 0., .06, .8)
    v = .92 * m.state(T, P=P, x=x, phase="liquid").molar_volume if rigid else None
    return eq.Problem(T=T, P=P, feed=eq.Amounts({W: 1., H: .09, A: .03, B: .06, "HA": .8}), phases=[
        eq.Phase("left", kind="liquid", support=[W, H, A], composition_guess=fractions(1., .03, .03),
                 pressure_offset_pa=2e5, confined_carriers=[A]),
        eq.Phase("right", kind="liquid", support=[H, B, "HA"], composition_guess=[x[1], x[3], x[4]],
                 pressure_offset_pa=eq.Free(1e5) if rigid else -1e5, volume_m3=v, confined_carriers=[B])])


@pytest.mark.parametrize("rigid", [False, True])
def test_compartment_actions(rigid: bool) -> None:
    m = electrolyte((0, 1, -1, -1, 0))
    p = confined(m, rigid)
    r, c = solve(m, p), eq.compile_problem(m, p)
    audit(m, r)
    close(r.confined_charge, [-.03, -.06])
    if not rigid:
        close(r.relative_pressure_pa(1), -3e5)
    obs = Observable(K.PotentialDifference, 1, 0)
    of = ("PotentialDifference", "right", "left")
    unbalanced = D(0., 0., [0., 0., 0., .01, 0.], [])
    refused = eq.derivative(m, r, of, unbalanced)
    assert refused.action is None and refused.status == eq.SolvedStateActionStatus.IonicInsertion
    mechanical = D(0., 0., [], [], phase_volumes_m3=[1e-6]) if rigid else D(0., 0., [], [], pressure_offsets_pa=[0., 5e7])
    pressure, feed, theta = D(0., 5e7, [], []), D(0., 0., [0., .01, .01, 0., 0.], []), D(0., 0., [], [.1])
    for d in [pressure, feed, theta, mechanical, D(10., 0., [], [])]:
        [check] = eq.solved_state_difference(c, r, [obs], d, 1e-5, 1e-6, 10.)
        assert check.status == "passed", check.cause
        close(eq.derivative(m, r, of, d).action, check.exact)
    name = "phase_volumes_m3" if rigid else "pressure_offsets_pa"
    close(eq.derivative(m, r, ("PhaseVolume" if rigid else "PressureOffset", "right"), (name, "right")).action, 1.)
    for vary, probe in [(pressure, feed), (theta, mechanical)]:
        def mixed(a: D, b: D) -> Any:
            return eq.solved_state_actions(c, r, eq.SolvedStateActionRequest([obs], [a, b])).results[0].action
        def first(h: float) -> Any:
            other = electrolyte((0, 1, -1, -1, 0), kij=.03 + (h*.1 if vary is theta else 0.))
            at = solve(other, replace(p, P=P+h*vary.pressure_pa))
            return eq.derivative(other, at, of, probe).action
        close(mixed(vary, probe), mixed(probe, vary))
        # ALG-ACTIONS accounts for subtraction of rounded first actions.
        exact = mixed(vary, probe)
        for h in (1e-5, 5e-6):
            plus, minus = first(h), first(-h)
            rounding = np.finfo(float).eps * (abs(plus)+abs(minus))/(2*h)
            assert abs(exact - (plus-minus)/(2*h)) <= 1e-6*abs(exact) + 10*rounding


@pytest.mark.parametrize("charge", [0, 1])
def test_local_pressure_state_and_reaction_actions(charge: int) -> None:
    m = electrolyte((0, charge, -charge, 0), kij=0.)
    phase = eq.Phase("L", kind="liquid", pressure_offset_pa=50e6)
    feed = eq.Amounts({W: 1., H: .02, A: .02, B: .1})
    point = StatePoint(m, temperature=T, pressure=P, feed=feed, phase=phase)
    direct = StatePoint(m, temperature=T, pressure=P+50e6, feed=feed, phase="Liquid")
    for name in ("pressure", "density", "logFugacityCoefficient.Dpressure"):
        close(point.phase("L")[name], direct.phase("L")[name])

    p = eq.Problem(T=T, P=P, feed=feed, phases=[phase],
        neutral_reference=eq.NeutralReference(solvent=W, solute_molality_ratios={H: 1., A: 1., B: 1.},
                                              standard_molality_mol_per_kg=1.),
        reactions=[eq.Reaction({H: 1., A: 1., B: -1.}, name="HA", equilibrium_constant=1e-5, reference=REFERENCE)])
    rows = []
    for problem in (p, replace(p, P=P+50e6, phases=[replace(phase, pressure_offset_pa=0.)])):
        r = solve(m, problem)
        assert r.identified_phase_states(eq.compile_problem(m, problem)) == [DensityBranch.Liquid]
        row, = eq.reaction_activities(m, r)
        dt, dp, dw, dh, da, db = row.log_pressure_quotient_actions
        # Single-ion directions violate charge balance. All neutral columns must be finite.
        if charge:
            assert dh is None and da is None
        rows.append([row.log_quotient, row.log_pressure_quotient, dt, dp, dw, db] + ([] if charge else [dh, da]))
    close(*rows)


def test_osmotic_state_point() -> None:
    m = electrolyte(kij=0.)
    p = osmotic(m)
    r = solve(m, p)
    expected = {label: r.phase_pressure_closures[i].target_pressure_pa for i, label in enumerate(("water", "salt"))}
    assert not isinstance(p.phases, eq.Discover)
    for phases in (p.phases, tuple(reversed(p.phases))):
        point = StatePoint(m, temperature=T, pressure=P, feed=p.feed, phase=phases)
        close(point.pressure, P)
        for i, label in enumerate(("water", "salt")):
            view = point.phase(label)
            direct = StatePoint(m, temperature=T, pressure=expected[label], fraction=r.phase_mole_fractions(i), phase="Liquid")
            for name in ("pressure", "density", "logFugacityCoefficient.Dpressure"):
                close(view[name], direct.phase("L")[name])


def test_titrant_state_point() -> None:
    m = electrolyte()
    p, closed = open_case(m, eq.PH("L", H, W, 5.))
    point = StatePoint(m, temperature=p.T, pressure=p.P, feed=p.feed, phase=p.phases, titrants=p.titrants)
    assert point.result is not None and point.success
    close(point.result.solved_feed_mol, closed.solved_feed_mol)

    # Multi-phase titrated StatePoint.fraction must report normalized solved_feed_mol, not base feed.
    base = {W: 1., H: .05, A: .05, B: .5}
    phases = [eq.Phase("L", kind="liquid", support=[W, H, A, B]), eq.Phase("V", kind="vapor", support=[W, B])]
    closed_tp = solve(m, eq.Problem(T=300., P=1.6e5, feed=eq.Amounts({W: 1., H: .06, A: .06, B: .5}), phases=phases))
    assert closed_tp.phase_count == 2
    cond = eq.LoadingRatio("L", {H: 1.}, {W: 1.}, eq.condition(m, closed_tp, eq.LoadingRatio("L", {H: 1.}, {W: 1.}, 0.05)).actual)
    two_phase = eq.Problem(
        T=300., P=1.6e5, feed=eq.Amounts(base), phases=phases,
        titrants=[eq.Titrant("acid", {H: 1., A: 1.}, -0.02, 0.05, 0.005, cond)],
    )
    tp = StatePoint(m, temperature=two_phase.T, pressure=two_phase.P, feed=two_phase.feed,
                    phase=two_phase.phases, titrants=two_phase.titrants)
    assert tp.result is not None and tp.success and tp.result.phase_count == 2
    solved = tp.result.solved_feed_mol
    assert solved is not None
    expected_fraction = tuple(v / sum(solved) for v in solved)
    close(tp.fraction, expected_fraction)
    assert any(abs(a - b) > 1e-4 for a, b in zip(tp.fraction, tp.result.feed_composition, strict=True))
