"""#468 A22 ordering and A23a same-law checks. No experimental claim."""
from dataclasses import replace
from math import log

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, DensityBranch, Mixture, Parameters, equilibrium as eq
from tests.equilibrium.test_hydrate_h1b import P0, ROW, SITES, T0, VOLUME, lattice, reference
from tests.packets import PACKETS

# FeOs 0.10.3, validation/benchmarks/2026-hydrate-dissociation-a23a/results/feos_a23a_reference.csv
# Same-law inputs only. P° = 101325 Pa, V_beta and [260, 300] K are synthetic.
REFERENCE = [
    ("methane", 274., 2896024.346911083), ("methane", 278., 4237142.20093462),
    ("methane", 282., 6277668.061037572), ("methane", 286., 9511099.120682238),
    ("CO2", 274., 1257724.4327228684), ("CO2", 276., 1544797.43341512),
    ("CO2", 278., 1906640.4798182605), ("CO2", 280., 2370202.0465738876),
]


def guest(a: float, b: float) -> eq.GuestOccupancy:
    # Antunes Table 2 prints 10^3 A in K/atm.
    return eq.GuestOccupancy.TwoParameter(a/(1000*P0), b, 260., 300.)


def case(gas: str, t: float) -> tuple[Mixture, eq.Problem]:
    model = Mixture(Parameters.from_packets(PACKETS, [("nasrifar-2010-mdea/1", ["water", gas])],
                                            k_ij={("water", gas): 0.}))
    sites = SITES if gas == "methane" else ((1/23, .2474, 3410.), (3/23, 42.46, 2813.))
    cage = eq.CageHydrate([eq.Cage(n, {gas: guest(a, b)}) for n, a, b in sites])
    solid = replace(lattice(cage), name="sI", amount=eq.Saturated())
    return model, eq.Problem(T=t, P=eq.Free(3e6 if gas == "methane" else 1.5e6),
                             phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")],
                             feed=eq.Amounts({"water": 1., gas: .5}), neutral_reference=reference(gas),
                             solids=[solid], row_tolerance=ROW)


@pytest.mark.parametrize(("gas", "t", "expected"), REFERENCE)
def test_same_law(gas: str, t: float, expected: float) -> None:
    model, problem = case(gas, t)
    result = eq.solve_equilibrium(model, problem)
    assert result.success and result.pressure is not None, (result.message, result.coordinates)
    label = result.identified_phase_states(eq.compile_problem(model, problem))[1]
    error = abs(result.pressure-expected)/expected
    print("A23a", gas, t, result.pressure, expected, error, label)
    assert error <= 1e-6
    if gas == "CO2":
        assert label == DensityBranch.Vapor


@pytest.mark.parametrize("gas", ["methane", "CO2"])
def test_cold_px(gas: str) -> None:
    model, problem = case(gas, 278.)
    tx = eq.solve_equilibrium(model, problem)
    assert tx.success and tx.pressure is not None, tx.message
    px = eq.solve_equilibrium(model, replace(problem, T=eq.Free(280.), P=tx.pressure))
    assert px.success and px.temperature is not None, px.message
    print("cold Px", gas, px.temperature, tx.pressure)
    assert px.temperature == pytest.approx(278., rel=1e-10, abs=0.)


def structures() -> list[eq.Solid]:
    # Osiadacz Table 2 liquid branch, synthetic P°, V_beta and validity intervals.
    def thermal(mu: float, h: float) -> eq.ReactionLogPolynomial:
        v = h + 38.12*T0 + .141*T0**2/2
        return eq.ReactionLogPolynomial((mu-v)/(R*T0)+.141*T0/(2*R), v/R, (38.12+.141*T0)/R,
                                        -.141/(2*R), T0, 260., 300., "pure-liquid")
    excluded = eq.GuestOccupancy.Excluded()
    first = eq.CageHydrate([eq.Cage(n, {"methane": guest(a, b), "propane": excluded}) for n, a, b in SITES])
    second = eq.CageHydrate([
        eq.Cage(2/17, {"methane": guest(.2207, 3453.), "propane": excluded}),
        eq.Cage(1/17, {"methane": guest(100., 1916.), "propane": guest(5.455, 4638.)})])
    return [replace(lattice(first), name="sI", amount=eq.Saturated(), correlation=thermal(1263.60, -4620.42),
                    molar_volume_m3_per_mol=VOLUME),
            replace(lattice(second), name="sII", amount=eq.Saturated(), correlation=thermal(883.82, -4984.42),
                    molar_volume_m3_per_mol=23.1950e-6)]


def comparison(fraction: float) -> tuple[Mixture, eq.Problem]:
    # The water–propane zero is synthetic. Explicitly specify every propane pair.
    model = Mixture(Parameters.from_packets(PACKETS, [("nasrifar-2010-mdea/1", ["water", "methane"]),
                                                      ("gross-2001-propane/4", ["propane"])],
                                            k_ij={("water", "methane"): 0., ("water", "propane"): 0.,
                                                  ("methane", "propane"): 0.}))
    feed = eq.Amounts({"water": 1., "methane": .5*(1-fraction), "propane": .5*fraction})
    _, base = case("methane", 278.)
    return model, replace(base, feed=feed, neutral_reference=reference("methane", "propane"), solids=structures())


@pytest.mark.parametrize(("fraction", "winner"), [(0., "sI"), (.05, "sII")])
def test_order(fraction: float, winner: str) -> None:
    model, p = comparison(fraction)
    forward = eq.cage_onsets(model, p)
    backward = eq.cage_onsets(model, replace(p, solids=list(reversed(p.solids))))
    assert len(forward) == len(backward) == 2
    for a, b in zip(forward, backward, strict=True):
        print("A22", fraction, a.name, a.selection, a.result.pressure, b.result.pressure, a.competitors)
        assert a.result.success and b.result.success, (a.result.message, b.result.message)
        assert (a.name, a.selection, a.result.coordinates, a.competitors) == (
            b.name, b.selection, b.result.coordinates, b.competitors)
        assert a.selection == (eq.CageSelection.Selected if a.name == winner else eq.CageSelection.Rejected)
        other, = [v for v in p.solids if v.name != a.name]
        assert a.result.pressure is not None
        monitor = replace(p, P=a.result.pressure, solids=[replace(other, amount=eq.Pinned(0.))])
        replay = eq.solve_equilibrium(model, monitor)
        assert replay.success, replay.message
        site, = replay.cage_occupancy
        assert site is not None and site.saturation_term > 0.
        assert a.competitors[other.name] == pytest.approx(log(10.)*replay.solid_affinity_decades[0], abs=ROW, rel=0.)


def test_coincident_and_outside_domain() -> None:
    model, p = case("methane", 278.)
    target, = p.solids
    copy = replace(target, name="copy")
    pair = eq.cage_onsets(model, replace(p, solids=[target, copy]))
    assert len(pair) == 2 and all(row.selection == eq.CageSelection.Selected for row in pair)
    limited = replace(copy, pressure_max_pa=4e6)
    candidates = eq.cage_onsets(model, replace(p, solids=[target, limited]))
    result, = [v for v in candidates if v.name == "sI"]
    assert result.selection == eq.CageSelection.Undecided and result.competitors == {"copy": None}


def guest_interval(solid: eq.Solid, lo: float, hi: float) -> eq.Solid:
    assert solid.cage is not None
    site, *rest = solid.cage.cages
    coeff = site.guests["methane"].coefficients
    assert coeff is not None
    law = eq.GuestOccupancy.TwoParameter(coeff[0], coeff[1], lo, hi)
    return replace(solid, cage=eq.CageHydrate([replace(site, guests={**site.guests, "methane": law}), *rest]))


@pytest.mark.parametrize("tol", [ROW, 1e-6])
@pytest.mark.parametrize(("seed", "pressure", "lo", "hi"), [(280., 4e6, 279., 290.), (275., 4237142.2, 260., 277.)])
def test_guest_limit(tol: float, seed: float, pressure: float, lo: float, hi: float) -> None:
    model, p = case("methane", 278.)
    solid = guest_interval(p.solids[0], lo, hi)
    r = eq.solve_equilibrium(model, replace(p, T=eq.Free(seed), P=pressure, solids=[solid], row_tolerance=tol))
    assert not r.success and "guest methane" in r.message and f"[{lo:g}, {hi:g}]" in r.message, r.message


@pytest.mark.parametrize("limit", ["guest", "law", "pressure", "px"])
def test_unavailable_competitor(limit: str) -> None:
    model, p = comparison(0.)
    first, other = p.solids
    if limit == "guest":
        other = guest_interval(other, 279., 300.)
    elif limit == "law":
        c = other.correlation
        assert c is not None
        other = replace(other, correlation=eq.ReactionLogPolynomial(
            c.a, c.b, c.c, c.d, c.reference_temperature, 279., 300., c.standard_state_id, c.e, c.f))
    elif limit == "pressure":
        other = replace(other, pressure_max_pa=2.9e6)
    else:
        p = replace(p, T=eq.Free(280.), P=4244900.)
        other = guest_interval(other, 260., 277.)
    a, b = eq.cage_onsets(model, replace(p, solids=[first, other]))
    assert a.result.success and a.selection == eq.CageSelection.Undecided, a.result.message
    assert a.competitors == {"sII": None}
    if limit == "px":
        assert a.result.temperature == pytest.approx(278., abs=.001)
    else:
        assert a.result.pressure == pytest.approx(4.2449e6, abs=50.)
    assert b.selection == eq.CageSelection.SolveFailed and not b.result.success
    assert "outside" in b.result.message, b.result.message
    declared = b.result.declaration
    assert declared is not None
    assert declared.temperature.value == (280. if limit == "px" else 278.)
    assert declared.pressure.value == (4244900. if limit == "px" else 3e6)
