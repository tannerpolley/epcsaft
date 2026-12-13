"""Fixed-branch AD clients must see the native values, columns and refusals."""

from collections.abc import Sequence
from math import isclose, isfinite, sumprod

import pytest

from epcsaft import (
    DensityActionDirection, DensityBranch, Mixture, Parameters, PressureActionDirection,
    PropertyActionBatch, PropertyActionStatus, PropertyObservable as O, ad, equilibrium as eq,
)
from tests.native_inputs import A_RECORD, dimer_problem, mixed_difference, twin_ethane
from tests.packets import parameters_json


@pytest.fixture
def binary() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))


@pytest.fixture
def salt() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 3),
        components=("water", "lithium-cation", "chloride-anion"),
    ))


def same(actual: float, expected: float) -> None:
    # Same-Engine relative comparison from CODING_STANDARDS, exact at zero.
    assert isfinite(actual) and isfinite(expected) and isclose(actual, expected, rel_tol=1e-10)


def check_products(mapping: ad.ActionMap, v: Sequence[float], w: Sequence[float],
                   direct: PropertyActionBatch) -> None:
    point = mapping.point
    tangent, adjoint = mapping.jvp(point, v), mapping.vjp(point, w)
    assert mapping.value(point) == tuple(row.value for row in direct.results)
    for actual, row in zip(tangent, direct.results, strict=True):
        assert row.action is not None
        same(actual, row.action)
    same(sumprod(w, tangent), sumprod(adjoint, v))


def test_binary_columns_and_mixed_actions(binary: Mixture) -> None:
    x = [0.4, 0.6]
    obs = [O.ResidualEnthalpy, O.ResidualEntropy]
    mapping = ad.density(binary, 295, 5000, x=x, observables=obs)
    x.reverse()
    obs.clear()
    q = mapping.point
    assert q == (295, 5000, 0.4)
    assert mapping.inputs == (("T", "K"), ("rho", "mol/m^3"), ("x[methane]", "1"))
    assert mapping.outputs == (("ResidualEnthalpy", "J/mol"), ("ResidualEntropy", "J/(mol K)"))
    direct = binary.density_actions(295, 5000, x=(0.4, 0.6), observables=[O.ResidualEnthalpy, O.ResidualEntropy],
                                    directions=[DensityActionDirection(1, 20, (0.02, -0.02))])
    check_products(mapping, (1, 20, 0.02), (0.25, -2), direct)
    ds = ((1.0, 0.0, 0.0), (0.0, 20.0, 0.0), (0.0, 0.0, 0.02))
    physical = [(t, rho, (dx, -dx)) for t, rho, dx in ds]

    def enthalpy(t: float, rho: float, fractions: tuple[float, ...]) -> float:
        return binary.state(t, rho=rho, x=fractions).residual_enthalpy

    for k in range(1, 4):
        actual = mapping.mixed(q, *ds[:k])
        reverse = mapping.mixed(q, *reversed(ds[:k]))
        for value, swapped, row in zip(actual, reverse, mapping.jacobian(q, *ds[:k-1]), strict=True):
            same(value, swapped)
            same(value, sumprod(row, ds[k-1]))
        # Same stencil, physical scales and error bounds as test_actions.py.
        reference = mixed_difference(enthalpy, 295, 5000, (0.4, 0.6), physical[:k], 0.1)
        assert isfinite(reference) and isclose(actual[0], reference, rel_tol=2e-5, abs_tol=2e-8)
    with pytest.raises(ValueError, match="at most three"):
        mapping.jacobian(q, *ds)
    with pytest.raises(ValueError, match="at most three"):
        mapping.mixed(q, *ds, ds[0])


def test_salt_pressure_columns_and_composition(salt: Mixture) -> None:
    obs = (O.LogFugacityCoefficient, O.ResidualEnthalpy)
    x = (0.98, 0.01, 0.01)
    mapping = ad.pressure(salt, 298.15, 1e5, phase="liquid", x=x, observables=obs)
    assert mapping.inputs[-1] == ("x[lithium-cation]", "1")
    assert mapping.outputs[:3] == tuple((f"LogFugacityCoefficient[{c}]", "1") for c in salt.component_ids)
    direct = salt.pressure_actions(298.15, 1e5, phase="liquid", x=x, observables=obs,
                                   directions=[PressureActionDirection(1, 1000, (-0.002, 0.001, 0.001))])
    check_products(mapping, (1, 1000, 0.001), (0.3, -1, 2, 0.01), direct)
    moved = salt.state(298.15, P=1e5, phase="liquid", x=(0.96, 0.02, 0.02))
    same(mapping.value((298.15, 1e5, 0.02))[-1], moved.residual_enthalpy)
    with pytest.raises(ValueError, match="3 finite coordinates"):
        mapping.jvp(mapping.point, (0, 0, -0.002, 0.001, 0.001))


def test_singular_ionic_insertion_keeps_values_and_regular_rows(salt: Mixture) -> None:
    mapping = ad.pressure(salt, 298.15, 1e5, phase="liquid", x=(1, 0, 0),
                          observables=(O.ResidualEnthalpy, O.LogFugacityCoefficient))
    q = mapping.point
    assert all(map(isfinite, mapping.jvp(q, (1, 0, 0))))
    with pytest.raises(ad.ActionUnavailable, match="IonicInsertion") as caught:
        mapping.vjp(q, (1, 0, 0, 0))
    batch = caught.value.native
    assert isinstance(batch, PropertyActionBatch)
    assert batch.results[0].action is not None
    assert batch.results[2].status == PropertyActionStatus.IonicInsertion
    assert batch.results[2].action is None
    assert tuple(row.value for row in batch.results) == mapping.value(q)


def test_pressure_branch_and_missing_property(binary: Mixture) -> None:
    opts = (O.ResidualEnthalpy,)
    with pytest.raises(ad.ActionUnavailable, match="branch_mismatch") as caught:
        ad.pressure(binary, 180, 3e6, phase="vapor", x=(0.3, 0.7), observables=opts)
    batch = caught.value.native
    assert isinstance(batch, PropertyActionBatch)
    assert batch.diagnostics.stable_root_count == 1 and batch.diagnostics.returned_branch == DensityBranch.Liquid
    single = ad.pressure(binary, 300, 1e5, phase="vapor", x=(0.3, 0.7), observables=opts)
    assert single.branches == ((DensityBranch.Vapor, DensityBranch.Unspecified),)
    assert isfinite(single.jvp(single.point, (1, 0, 0))[0])
    vapor = ad.pressure(binary, 180, 1e5, phase="vapor", x=(0.3, 0.7), observables=opts)
    with pytest.raises(ad.ActionUnavailable, match="branch changed"):
        vapor.value((180, 3e6, 0.3))
    with pytest.raises(ad.ActionUnavailable, match="density domain is empty"):
        vapor.jvp((180, 1e25, 0.3), (1, 0, 0))
    missing = ad.density(binary, 300, 5000, x=(0.4, 0.6), observables=(O.TotalEnthalpy, *opts))
    with pytest.raises(ad.ActionUnavailable, match="MissingThermochemistry"):
        missing.value(missing.point)


def test_solved_feed_and_pressure_density_through_third_order(binary: Mixture) -> None:
    problem = eq.Problem(T=180, P=3e6, phases=[eq.Phase("L", kind="liquid")],
                         feed=eq.MoleFractions({"methane": 0.3, "ethane": 0.7}))
    state = eq.solve_equilibrium(binary, problem)
    obs = eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseMolarDensity)
    equilibrium = ad.solved(binary, state, observables=[obs])
    root = ad.pressure(binary, 180, 3e6, phase="liquid", x=(0.3, 0.7), observables=[])
    q = equilibrium.point
    assert q == root.point and root.inputs == equilibrium.inputs
    assert equilibrium.outputs[0].unit == root.outputs[0].unit == "mol/m^3"
    assert equilibrium.branches == root.branches == ((DensityBranch.Liquid, DensityBranch.Liquid),)
    assert equilibrium.value(q) == tuple(state.molar_densities)
    moved = (181.0, 3.01e6, 0.29)
    same(equilibrium.value(moved)[0], root.value(moved)[0])
    ds = ((1, 0, 0), (0, 10000, 0), (0, 0, 0.01))
    for k in range(1, 4):
        same(equilibrium.mixed(q, *ds[:k])[0], root.mixed(q, *ds[:k])[0])
    for partial, direct in zip(equilibrium.vjp(q, (1,)), root.vjp(q, (1,)), strict=True):
        same(partial, direct)


def test_reacting_cp_refuses_second_order_and_uses_absolute_feed() -> None:
    model = twin_ethane(A_RECORD, [])
    problem = dimer_problem(260, None)
    result = eq.solve_equilibrium(model, problem)
    obs = eq.SolvedStateObservable(eq.SolvedStateObservableKind.EquilibriumIsobaricHeatCapacity)
    mapping = ad.solved(model, result, observables=[obs])
    assert mapping.point == (260, 3e6, 2, 0.2)
    assert mapping.inputs[2:] == (("n[s0]", "mol"), ("n[s1]", "mol"))
    assert mapping.outputs[0].unit == "J/(mol-feed K)"
    d = (0, 0, 1, 0)
    exact = eq.derivative(model, result, obs, ("feed_amounts_mol", "s0"))
    assert exact.action is not None
    same(mapping.jvp(mapping.point, d)[0], exact.action)
    with pytest.raises(ValueError, match="first actions only"):
        mapping.mixed(mapping.point, d, d)


def test_moved_equilibrium_keeps_coalescence_cause(binary: Mixture) -> None:
    problem = eq.Problem(T=180, P=5e5, feed=eq.Amounts({"methane": 0.3, "ethane": 0.7}),
                         phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")])
    state = eq.solve_equilibrium(binary, problem)
    mapping = ad.solved(binary, state, observables=[eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseAmount)])
    with pytest.raises(ad.ActionUnavailable, match="coalesced") as caught:
        mapping.jvp((250, 1e5, 0.3, 0.7), (1, 0, 0, 0))
    refused = caught.value.native
    assert isinstance(refused, eq.EquilibriumResult)
    assert refused.topology_event == eq.TopologyEvent.PhasesCoalesced
    assert mapping.value(mapping.point) == (state.amounts[0],)
