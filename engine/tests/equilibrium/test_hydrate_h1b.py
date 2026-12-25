"""Fixed-TP cage witnesses with synthetic P°, sI volume and validity interval."""
from dataclasses import replace
from math import exp, log, log1p

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, ParameterError, Parameters, equilibrium as eq
from epcsaft.eos import property_asl_record
from tests.native_inputs import HALITE_SPECIES, halite_calorics
from tests.packets import parameters_json

P0, VOLUME, T0 = 101325., 22.6695e-6, 273.15
ROW = 1e-10
SITES = ((1/23, 0.7228, 3187.), (3/23, 23.35, 2653.))


def lattice(cage: eq.CageHydrate) -> eq.Solid:
    # Antunes et al. (2018), Table 2, liquid branch.
    v = -4622.6 + 37.32*T0 + 0.179*T0**2/2
    law = eq.ReactionLogPolynomial((1263.-v)/(R*T0) + 0.179*T0/(2*R), v/R, (37.32+0.179*T0)/R,
                                   -0.179/(2*R), T0, 260., 300., "pure-liquid")
    return eq.Solid("lattice", formula={"water": 1.}, amount=eq.Pinned(0.), cage=cage, correlation=law,
                    reference=eq.ReactionReference(eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, P0),
                    molar_volume_m3_per_mol=VOLUME)


def reference(*solutes: str) -> eq.NeutralReference:
    return eq.NeutralReference(solvent="water", standard_molality_mol_per_kg=1.,
                               solute_molality_ratios=dict.fromkeys(solutes, 1.),
                               species_reference={"water": eq.SpeciesReference.PureLiquid})


def test_guest_fugacity_and_readback() -> None:
    model = Mixture(Parameters.from_json(parameters_json("nasrifar-2010-mdea", 1), components=["water", "methane"]))
    t, p = 280., 3e6
    sites = [eq.Cage(n, {"methane": eq.GuestOccupancy.TwoParameter(a/(1000*P0), b, 260., 300.)})
             for n, a, b in SITES]
    solid = lattice(eq.CageHydrate(sites))
    excluded = replace(solid, name="excluded", cage=eq.CageHydrate([
        eq.Cage(n, {"methane": eq.GuestOccupancy.Excluded()}) for n, _, _ in SITES]))
    problem = eq.Problem(T=t, P=p, phases=[eq.Phase("L", kind="liquid", composition_guess=[.999, .001]),
                                          eq.Phase("V", kind="vapor", composition_guess=[.001, .999])],
                         solids=[solid, excluded], feed=eq.Amounts({"water": 1., "methane": .5}),
                         neutral_reference=reference("methane"), row_tolerance=ROW)
    r = eq.solve_equilibrium(model, problem)
    assert r.success, r.message
    filled, empty = r.cage_occupancy
    assert filled is not None and empty is not None and empty.hydration_number is None
    assert empty.empty_fraction == [1., 1.]
    x = r.phase_mole_fractions(1)
    phi = model.state(t, P=p, x=x, phase="vapor").log_fugacity_coefficient
    assert phi and phi[1] is not None
    fugacity = x[1]*exp(phi[1])*p
    weights = [a/(1000*P0*t)*exp(b/t)*fugacity for _, a, b in SITES]
    expected = sum(n*log1p(w) for (n, _, _), w in zip(SITES, weights))
    actual = log(10.)*(r.solid_affinity_decades[0]-r.solid_affinity_decades[1])
    theta = [w/(1+w) for w in weights]
    error = max(abs(row[0]-q) for row, q in zip(filled.theta, theta))
    print("gas delta", actual, "error", abs(actual-expected), "theta error", error)
    assert abs(actual-expected) < ROW and error < ROW
    assert filled.empty_fraction == pytest.approx([1-q for q in theta], rel=0., abs=ROW)
    uptake = sum(n*q for (n, _, _), q in zip(SITES, theta))
    assert filled.trapped_guest_moles_per_water == pytest.approx([uptake], rel=0., abs=ROW)
    assert filled.hydration_number == pytest.approx(1/uptake, rel=ROW)


@pytest.mark.parametrize("t", [280., 298.15])
def test_gas_free_activity(t: float) -> None:
    model = Mixture(Parameters.from_json(parameters_json("held-2014-nacl-temperature-refit", 1),
                                          components=HALITE_SPECIES))
    p = 1e5
    pure = [1., 0., 0.]
    ref = model.reference(t, p, solvent_fractions=pure)
    solid = lattice(eq.CageHydrate([eq.Cage(n, {}) for n, _, _ in SITES]))
    def pure_log_phi(pressure: float) -> float:
        phi = model.state(t, P=pressure, x=pure, phase="liquid").log_fugacity_coefficient
        assert phi and phi[0] is not None
        return phi[0]

    # Independent Gibbs-Helmholtz integral from the heat-capacity difference.
    offset = t-T0
    dh = -4622.6 - 37.32*offset + 0.179*offset**2/2
    ds = (-4622.6-1263.)/T0 + (-37.32-0.179*T0)*log(t/T0) + 0.179*offset
    baseline = pure_log_phi(p)-pure_log_phi(P0)+log(p/P0) - (dh-t*ds + VOLUME*(p-P0))/(R*t)
    affinities = []
    for salt in (0., 1., 3.):
        feed = eq.Molalities(dict.fromkeys(HALITE_SPECIES[1:], salt), solvent=("water",), solvent_mass_kg=1.)
        problem = eq.Problem(T=t, P=p, phases=[eq.Phase("L", kind="liquid")], solids=[solid], feed=feed,
                             neutral_reference=reference(*HALITE_SPECIES[1:]), row_tolerance=ROW)
        r = eq.solve_equilibrium(model, problem)
        assert r.success, r.message
        site, = r.cage_occupancy
        assert site is not None and site.theta == [[], []] and site.empty_fraction == [1., 1.]
        assert site.saturation_term == 0. and site.hydration_number is None
        affinity = log(10.)*r.solid_affinity_decades[0]
        aw = ref.solvent_activity(x=r.phase_mole_fractions(0)).solvent_activity
        assert aw is not None
        error = abs(affinity-baseline-log(aw))
        print("brine", t, salt, affinity, "ln a_w", log(aw), "error", error)
        assert error < ROW
        affinities.append(affinity)
    assert affinities[0] > affinities[1] > affinities[2]


def test_mapping_calorics_and_snapshot_refusals() -> None:
    model = Mixture(Parameters.from_json(parameters_json("nasrifar-2010-mdea", 1), components=["water", "methane"]))
    ref = reference("methane")
    solid = lattice(eq.CageHydrate([]))
    request = eq.problem_from_mapping({
        "T": 280., "P": 3e6, "feed": eq.Amounts({"water": 1., "methane": .001}),
        "phases": [eq.Phase("L", kind="liquid")], "neutral_reference": ref,
        "solids": [{"name": solid.name, "formula": solid.formula, "reference": solid.reference,
                    "amount": solid.amount, "molar_volume_m3_per_mol": VOLUME, "correlation": solid.correlation,
                    "cage": {"cages": [{"multiplicity_per_water": 1/23, "guests": {"methane": {
                        "kind": "TwoParameter", "a_k_per_pa": 0.7228/(1000*P0), "b_k": 3187.,
                        "temperature_min_k": 260., "temperature_max_k": 300.}}}]}}]})
    eq.compile_problem(model, request)
    with pytest.raises(ParameterError, match="cage"):
        property_asl_record(model, solids=[request.solids[0]._native(model)], neutral_reference=ref._native(model))
    request.solids[0].calorics = halite_calorics()
    with pytest.raises(ParameterError, match="cage hydrate calorics"):
        eq.compile_problem(model, request)
