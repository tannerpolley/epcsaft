"""Fixed-TP hydrate amounts and incipient hydration numbers with synthetic P°, Vβ and intervals."""
import json
from dataclasses import replace
from math import exp, isfinite, log

import pytest

from epcsaft import Mixture, ParameterError, Parameters, equilibrium as eq
from tests.equilibrium.test_hydrate_h1b import P0, ROW, SITES, lattice, reference
from tests.equilibrium.test_hydrate_h2 import REFERENCE, case, comparison, guest
from tests.native_inputs import A_RECORD, records
from tests.packets import PACKETS

GUESTS = ("methane", "CO2")
SITES_MIXED = [(n, ((a, b), other)) for (n, a, b), other in
               zip(SITES, ((.2474, 3410.), (42.46, 2813.)), strict=True)]


def mixed() -> tuple[Mixture, eq.Problem]:
    model = Mixture(Parameters.from_packets(PACKETS, [("nasrifar-2010-mdea/1", ["water", *GUESTS])],
                    k_ij={("water", "methane"): 0., ("water", "CO2"): 0., GUESTS: 0.}))
    sites = [eq.Cage(n, {gas: guest(a, b) for gas, (a, b) in zip(GUESTS, laws, strict=True)})
             for n, laws in SITES_MIXED]
    solid = replace(lattice(eq.CageHydrate(sites)), name="sI", amount=eq.Free())
    return model, eq.Problem(T=278., P=3.5e6, phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")],
                             feed=eq.Amounts({"water": 1., "methane": .08, "CO2": .02}),
                             solids=[solid], neutral_reference=reference(*GUESTS), row_tolerance=ROW)


def test_mixed_guest_amounts() -> None:
    model, problem = mixed()
    result = eq.solve_equilibrium(model, problem)
    assert result.success and result.solid_present == [True], result.message
    n, = result.solid_amounts
    site, = result.cage_occupancy
    assert site is not None and .05 <= n <= .5 and result.hydrate_refusal is None
    assert abs(log(10.)*result.solid_affinity_decades[0]) <= ROW
    x = result.phase_mole_fractions(1)
    phi = model.state(278., P=3.5e6, x=x, phase="vapor").log_fugacity_coefficient
    assert phi and phi[1] is not None and phi[2] is not None
    fugacity = [x[1]*exp(phi[1])*3.5e6, x[2]*exp(phi[2])*3.5e6]
    for m, (_, laws) in enumerate(SITES_MIXED):
        weights = [a/(1000*P0*278.)*exp(b/278.)*f for (a, b), f in zip(laws, fugacity, strict=True)]
        expected = [w/(1+sum(weights)) for w in [1., *weights]]
        assert [site.empty_fraction[m], *site.theta[m]] == pytest.approx(expected, rel=0., abs=ROW)
    uptake = [sum(nu*site.theta[m][j] for m, (nu, _) in enumerate(SITES_MIXED)) for j in range(2)]
    assert site.trapped_guest_moles_per_water == pytest.approx(uptake, rel=ROW)
    assert site.hydration_number == pytest.approx(1/sum(uptake), rel=ROW)
    for j, (feed, q) in enumerate(zip([1., .08, .02], [1., *uptake], strict=True)):
        fluid = sum(v*result.phase_mole_fractions(i)[j] for i, v in enumerate(result.amounts))
        assert fluid + n*q == pytest.approx(feed, abs=ROW*1.1, rel=0.)


def test_excess_hydrate_phase() -> None:
    model, p = case("methane", 280.)
    solid = replace(p.solids[0], amount=eq.Free())
    problem = replace(p, P=8e6, feed=eq.Amounts({"water": 1., "methane": .3}), solids=[solid])
    r = eq.solve_equilibrium(model, problem)
    assert not r.success and r.hydrate_refusal == eq.HydrateRefusal.ExcessPhase, r.message
    assert all(name in r.message for name in ["sI", "L", "V"])
    monitor = eq.solve_equilibrium(model, replace(problem, solids=[replace(solid, amount=eq.Pinned(0.))]))
    assert monitor.success and r.coordinates == monitor.coordinates and r.amounts == monitor.amounts
    assert r.solid_present == [False] and r.solid_amounts == [0.] and r.solid_affinity_decades[0] > ROW
    assert r.cage_occupancy[0] is not None


@pytest.mark.parametrize(("feed", "present"), [(.001, True), (.0005, False)])
def test_binary_classification_and_action(feed: float, present: bool) -> None:
    model, problem = binary(feed)
    model = Mixture(model.parameters, thermochemistry=records(A_RECORD, A_RECORD))
    r = eq.solve_equilibrium(model, problem)
    assert r.success and r.solid_present == [present] and r.cage_occupancy[0] is not None, r.message
    assert (r.solid_amounts[0] > 0.) == present
    read = eq.compile_problem(model, problem)
    kind = eq.SolvedStateObservableKind
    for observable in (kind.SystemEnthalpy, kind.SystemEntropy, kind.SystemInternalEnergy):
        prop = r.system_property(read, observable)
        if present:
            assert prop.value is None and prop.status == eq.SolvedStateActionStatus.MissingThermochemistry
        else:
            assert prop.status == eq.SolvedStateActionStatus.Available
            assert prop.value is not None and isfinite(prop.value)
    request = eq.SolvedStateActionRequest([eq.SolvedStateObservable(eq.SolvedStateObservableKind.SolidAmount)],
                                         [eq.SolvedStateActionDirection(0., 1., [], [])])
    action, = eq.solved_state_actions(read, r, request).results
    assert action.action is None and action.status == eq.SolvedStateActionStatus.FreeCageHydrate


@pytest.mark.parametrize("second", ["hydrate", "pure", "non-TP"])
def test_free_declarations(second: str) -> None:
    model, p = mixed()
    first, = p.solids
    if second == "non-TP":
        p = replace(p, P=eq.Free(3e6))
        message = "Free cage hydrate requires fixed T and P"
    else:
        other = replace(first, name="second", cage=first.cage if second == "hydrate" else None)
        p = replace(p, solids=[first, other])
        message = "more than one Free cage" if second == "hydrate" else "Free pure solid"
    with pytest.raises(ParameterError, match=message):
        eq.compile_problem(model, p)


@pytest.mark.parametrize(("gas", "t", "pressure"), [v for v in REFERENCE if v[0] == "methane"])
def test_onset_hydration_number(gas: str, t: float, pressure: float) -> None:
    model, p = case(gas, t)
    r = eq.solve_equilibrium(model, p)
    assert r.success and r.solid_amounts == [0.] and r.pressure == pytest.approx(pressure, rel=1e-6)
    occ, = r.cage_occupancy
    assert occ is not None and occ.hydration_number is not None
    total = sum(n*row[0] for (n, _, _), row in zip(SITES, occ.theta, strict=True))
    assert occ.hydration_number == pytest.approx(1/total, rel=ROW)
    print("A25", t, r.pressure, occ.hydration_number, "Sum et al. (1997) 6.04 ± 0.03, T and P unverified")


def binary(feed: float) -> tuple[Mixture, eq.Problem]:
    model, p = case("methane", 280.)
    return model, replace(p, P=8e6, phases=[eq.Phase("L", kind="liquid")],
                          feed=eq.Amounts({"water": 1.-feed, "methane": feed}),
                          solids=[replace(p.solids[0], amount=eq.Free())])


def test_previous_absent() -> None:
    model, p = binary(.0005)
    absent = eq.solve_equilibrium(model, p)
    assert absent.success and absent.solid_present == [False]
    for target, present in [(p, False), (binary(.001)[1], True)]:
        starts = eq.solve_equilibrium_starts(model, target, [eq.EquilibriumStart(previous=absent)],
                                             eq.EquilibriumWorkLimits())
        r, = starts.results
        assert starts.selected == 0 and r is not None and r.success, starts.causes
        assert r.solid_present == [present] and (r.solid_amounts[0] > 0.) == present
        direct = eq.solve_equilibrium(model, target, start=absent)
        assert direct.success and direct.solid_amounts == pytest.approx(r.solid_amounts, abs=ROW, rel=0.)


def test_vanished_hydrate_export() -> None:
    model, p = binary(.001)
    saturated = eq.solve_equilibrium(model, p)
    x = saturated.phase_mole_fractions(0)[1] + 1e-9
    r = eq.solve_equilibrium(model, binary(x)[1])
    assert not r.success and r.hydrate_refusal == eq.HydrateRefusal.Classification, r.message
    assert r.solid_amounts == [0.] and log(10.)*r.solid_affinity_decades[0] > ROW
    candidate = r.vanished_hydrate
    assert candidate is not None and candidate.success and 0. < candidate.solid_amounts[0] <= 1e-8
    assert max(map(abs, candidate.residuals)) <= ROW
    for data in (r.to_dict(), json.loads(r.to_json())):
        assert data["solid_amounts"] == [0.]
        assert data["vanished_hydrate"]["solid_amounts"] == candidate.solid_amounts


def sii(p: eq.Problem, water: float) -> eq.Problem:
    return replace(p, P=3e6, feed=eq.Amounts({"water": water, "methane": .35, "propane": .15}),
                   solids=[replace(p.solids[1], amount=eq.Free())])


def test_sii_present_start_and_failed_export() -> None:
    model, p = comparison(.3)
    reference = eq.solve_equilibrium(model, sii(p, .9))
    assert reference.success
    target = sii(p, .7)
    cold = eq.solve_equilibrium(model, target)
    warm = eq.solve_equilibrium(model, target, start=reference)
    ordered = eq.solve_equilibrium_starts(model, target, [eq.EquilibriumStart(coordinates=reference.coordinates)],
                                          eq.EquilibriumWorkLimits())
    for r in (warm, ordered.results[0]):
        assert cold.success and r is not None and r.success, (cold.message, ordered.causes)
        assert r.phase_mole_fractions(0)[2] > .8
        assert r.amounts + r.solid_amounts == pytest.approx(cold.amounts + cold.solid_amounts, abs=ROW, rel=0.)
    # Beyond the three-phase lever interval, the liquid disappears.
    failed = eq.solve_equilibrium(model, sii(p, 1.4))
    assert not failed.success and failed.hydrate_refusal is None and failed.vanished_hydrate is None
    assert max(map(abs, failed.residuals)) > ROW
    for data in (failed.to_dict(), json.loads(failed.to_json())):
        assert data["phase_pressure_closures"] == [] and data["success"] is False


def test_propane_only_small_cage_excluded() -> None:
    model, p = comparison(1.)
    target = replace(sii(p, 1.), phases=[eq.Phase("L", kind="liquid")],
                     feed=eq.Amounts({"water": 1., "methane": 0., "propane": .001}))
    r = eq.solve_equilibrium(model, target)
    assert r.success and r.solid_present == [True], r.message
    site, = r.cage_occupancy
    assert site is not None and site.empty_fraction[0] == 1. and site.theta[0] == [0., 0.]
    assert site.theta[1][1] > 0. and r.solid_amounts[0] > 0.
    fluid = r.amounts[0]*r.phase_mole_fractions(0)[2]
    assert abs(fluid + r.solid_amounts[0]*site.theta[1][1]/17 - .001) <= ROW
