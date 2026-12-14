"""Halite in water at 298.15 K and 101325 Pa: the falsifier F1-F6 of the pure stoichiometric solid (#573, ADR 0013).

Held 2014 strategy-2 water/Na+/Cl-; Clarke and Glew 1985 (doi:10.1063/1.555730) Table 34 dissolution constants and
Table 17A solubility 6.1476 mol/kg; halite molar volume 27.1 cm3/mol from PHREEQC pitzer.dat (phreeqpython 1.6.2).
"""
from functools import cache
import dataclasses
import math
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, DomainWarning, Mixture, Parameters, equilibrium as eq
from epcsaft import regression as reg
from epcsaft.equilibrium import (
    EquilibriumResult, Free, Pinned, ReactionLogPolynomial, ReactionReference,
    ReferenceSourceBasis, SolvedStateActionDirection, SolvedStateActionRequest, SolvedStateObservable,
    SolvedStateActionStatus as Status, SolvedStateObservableKind as Kind, compile_problem, solid_activities, solve_equilibrium,
    solved_state_actions, solved_state_first_actions,
)
from tests.native_inputs import (
    HALITE_LAW as LAW, HALITE_LN_K as LN_K, HALITE_P as P, HALITE_PARAMETERS as PARAMETERS, HALITE_SPECIES as SPECIES,
    HALITE_T as T, HALITE_V_SOLID as V_SOLID, WATER_MOLAR_MASS as MW, halite_in_water as problem, halite_solid,
    held, held_parameters, same,
)
from tests.packets import parameters_json

MEASURED = 6.1476  # mol/kg, Table 17A
MISSING_HALITE_SLOPE = "solid halite has no admitted ln K temperature slope"


@cache
def model() -> Mixture:
    return held()


def law(a: float = LAW.a) -> ReactionLogPolynomial:
    return ReactionLogPolynomial(a, LAW.b, LAW.c, LAW.d, LAW.reference_temperature, 288.15, 308.15, "molality-infinite-dilution")


def solve(molality: float, amount: Free | Pinned = Free(), temperature: float = T, pressure: float = P,
          *, scalar_k: bool = False) -> EquilibriumResult:
    declaration = problem(molality, amount, temperature, pressure)
    if scalar_k:
        assert declaration.solids
        declaration.solids[0].correlation = None
        declaration.solids[0].equilibrium_constant = math.exp(LN_K)
    result = solve_equilibrium(model(), declaration)
    assert result.success, result.message
    assert max(abs(r) for r in result.classified_residuals) <= 1e-10
    return result


def liquid_molality(result: EquilibriumResult) -> float:
    return result.amounts[0] * result.mole_fractions[1]  # mol Na+ per the feed's 1 kg of water


def reference_log_ip(molality: float) -> float:
    """2 ln(m gamma_pm) - ln K from the independent Reference.activity owner; both use one infinite-dilution limit."""
    reference = model().reference(T, P, solvent_fractions=[1.0, 0.0, 0.0], ions=SPECIES[1:], stoichiometry=(1, 1))
    return 2.0 * math.log(molality * reference.activity(molality).mean_ionic_molality_scale) - LN_K


@pytest.mark.parametrize("scalar_k", [False, True], ids=["correlated_K", "scalar_K"])
def test_halite_exhaustion_actions(evidence: Any, scalar_k: bool) -> None:
    saturation = liquid_molality(solve(6.5))
    center = solve(saturation, Pinned(0.), scalar_k=scalar_k)
    water = eq.BoundaryPath(SolvedStateActionDirection(0., 0., [1. / MW, 0., 0.], []))
    warm = eq.BoundaryPath(SolvedStateActionDirection(1., 0., [0.] * 3, []))
    kind = eq.BoundaryKind.SolidExhausted
    missing = eq.BoundaryEvent(kind, "halite", center, water, status=eq.BoundaryStatus.Located)
    with pytest.warns(DomainWarning):
        refused = eq.boundary_actions(model(), missing).event
    assert refused.status == eq.BoundaryStatus.Unavailable and refused.cause == "missing_solid_locator"
    assert refused.boundary.solid_amounts == [0.]
    event = eq.BoundaryEvent(kind, "halite", center, water, status=eq.BoundaryStatus.Located,
                             locator=eq.BoundaryControls(0., 0., [0., 1., 1.]))
    location = eq.BoundaryLocation("water_kg", water, warm)
    with pytest.warns(DomainWarning):
        result = eq.boundary_actions(model(), event, [("SolidAmount", "halite"), ("SolidSaturationIndex", "halite")], location)
    assert {v.phase for v in result.domain_violations or ()} == {0}
    assert result.event.status == eq.BoundaryStatus.Transverse, result.event.cause
    assert result.event.boundary.success and result.event.boundary.solid_amounts == [0.]
    assert result.event.boundary.coordinates == center.coordinates
    assert result.event.center_radii is not None
    _, sodium, chloride = result.event.center_radii.feed_amounts_mol
    assert sodium == chloride > 0.
    present, absent = result.event.before, result.event.after
    assert present.actions is not None and absent.actions is not None
    assert all(row.status == Status.Available for row in present.actions.results + absent.actions.results)
    assert present.indicator.quantity == eq.BoundaryQuantity.SolidAmountFraction
    assert absent.indicator.quantity == eq.BoundaryQuantity.NegativeSaturationIndex
    amount, index = present.actions.results
    assert amount.unit == "mol" and amount.value == 0. and present.path_rate is not None
    # Each kg of added water dissolves the saturation molality while solid remains.
    same(evidence, "halite/event/solid_mol_per_arc", amount.action, -saturation * present.path_rate, rtol=1e-10)
    assert index.action == 0. and absent.actions.results[0].action == 0.
    assert absent.indicator.slope is not None and absent.indicator.slope > 0.
    same(evidence, "halite/event/SI_per_arc", absent.actions.results[1].action, -absent.indicator.slope, rtol=1e-10)

    assert result.location is not None
    location = result.location
    denominator, numerator = location.denominator, location.numerator
    assert denominator.status == Status.Available and denominator.resolved
    assert denominator.slope is not None and denominator.slope > 0.
    direct = eq.derivative(model(), center, ("SolidSaturationIndex", "halite"), warm.direction)
    if scalar_k:
        assert direct.status == Status.ReferenceUnavailable and direct.diagnostic_message is not None
        assert MISSING_HALITE_SLOPE in direct.diagnostic_message
        assert location.action is None and numerator.slope is None
        assert numerator.status == Status.ReferenceUnavailable, numerator.cause
        assert MISSING_HALITE_SLOPE in numerator.cause and location.cause == numerator.cause
    else:
        assert direct.status == Status.Available and direct.action is not None
        assert numerator.status == Status.Available and numerator.resolved and location.cause == ""
        same(evidence, "halite/event/water_kg_per_K", location.action, direct.action / denominator.slope, rtol=1e-10)


@pytest.mark.parametrize("scalar_k", [False, True], ids=["correlated_K", "scalar_K"])
def test_halite_exhaustion_temperature_indicators(scalar_k: bool) -> None:
    center = solve(liquid_molality(solve(6.5)), Pinned(0.), scalar_k=scalar_k)
    warm = eq.BoundaryPath(SolvedStateActionDirection(1., 0., [0.] * 3, []))
    event = eq.BoundaryEvent(eq.BoundaryKind.SolidExhausted, "halite", center, warm,
                             locator=eq.BoundaryControls(0., 0., [0., 1., 1.]))
    with pytest.warns(DomainWarning):
        result = eq.boundary_actions(model(), event, []).event
    assert result.boundary.success and result.boundary.coordinates == center.coordinates
    assert result.before.actions is None and result.after.actions is None
    before, after = result.before.indicator, result.after.indicator
    if scalar_k:
        assert result.status == eq.BoundaryStatus.Unavailable
        assert before.slope is None and after.slope is None
        assert (before.status, after.status) == (Status.ReferenceUnavailable, Status.ReferenceUnavailable), (
            before.cause, after.cause,
        )
        assert all(MISSING_HALITE_SLOPE in cause for cause in (before.cause, after.cause, result.cause))
    else:
        assert result.status == eq.BoundaryStatus.Transverse, result.cause
        assert before.resolved and after.resolved
        assert before.slope is not None and after.slope is not None and before.slope < 0. < after.slope


def test_halite_solubility_and_complementarity(evidence: Any) -> None:
    """F1 physical check of the Held 2014 set, F2 activity identity and F3 complementarity."""
    saturated = solve(6.5)
    m_s = liquid_molality(saturated)
    same(evidence, "halite/F1/solubility", m_s, MEASURED, rtol=0.030, atol=0.0)
    same(evidence, "halite/F2/ln-ion-product", reference_log_ip(m_s), 0.0, rtol=0.0, atol=1e-9)
    assert saturated.solid_affinity_decades[0] == pytest.approx(0.0, abs=1e-10)
    assert solid_activities(saturated) == [1.0]
    excess = solve(7.5)
    same(evidence, "halite/F3/feed-invariant-molality", liquid_molality(excess), m_s, rtol=1e-8, atol=0.0)
    for feed, result in ((6.5, saturated), (7.5, excess)):
        same(evidence, f"halite/F3/excess/{feed}", result.solid_amounts[0] + liquid_molality(result), feed,
             rtol=0.0, atol=1e-10 * feed)
    dilute = solve(5.0)
    assert dilute.solid_amounts == [0.0]
    assert solid_activities(dilute) == [None]
    assert dilute.solid_affinity_decades[0] < 0.0


@pytest.mark.release
@pytest.mark.parametrize(("temperature", "clarke_glew"), [(298.15, 6.1476), (323.15, 6.2741), (353.15, 6.4984)])
def test_halite_solubility_temperature(evidence: Any, temperature: float, clarke_glew: float) -> None:
    """Clarke–Glew Table 17A at three temperatures using the #375 aqueous and dissolution laws."""
    parameters = Parameters.from_json(parameters_json("held-2014-nacl-temperature-refit", 1), components=SPECIES)
    request = dataclasses.replace(problem(12.0, temperature=temperature, pressure=101300.0), solids=[halite_solid()])
    result = solve_equilibrium(Mixture(parameters), request)
    assert result.success, result.message
    same(evidence, f"halite/solubility/{temperature}", liquid_molality(result), clarke_glew,
         rtol=0.0, atol=0.03 * clarke_glew)


@pytest.mark.parametrize(("molality", "phreeqc"), [(5.0, -0.29986498), (6.0, -0.03325842)])
def test_pinned_halite_saturation_index(evidence: Any, molality: float, phreeqc: float) -> None:
    """F4a exact Pinned(0) identity; F4b Held ePC-SAFT against PHREEQC pitzer.dat (model against model)."""
    result = solve(molality, Pinned(0.0))
    index = result.solid_affinity_decades[0]
    same(evidence, f"halite/F4a/{molality}", index, reference_log_ip(molality) / math.log(10.0), rtol=0.0, atol=1e-9)
    evidence.compare(f"halite/F4b/{molality}", model=index, reference=phreeqc,
                     T_K=T, P_Pa=P, molality_mol_per_kg=molality, unit="decades")


@pytest.mark.parametrize("molality", [6.5, 7.5])
def test_halite_polymorph(evidence: Any, molality: float) -> None:
    """R4: a free same-formula solid with ln K + 0.01 stays absent at SI = -0.01/ln 10; halite is unchanged."""
    halite = problem(molality).solids[0]
    shifted = ReactionLogPolynomial(LAW.a + 0.01, LAW.b, LAW.c, LAW.d, LAW.reference_temperature, 288.15, 308.15,
                                    "molality-infinite-dilution")
    copy = dataclasses.replace(halite, name="halite-b", correlation=shifted)
    result = solve_equilibrium(model(), dataclasses.replace(problem(molality), solids=[halite, copy]))
    assert result.success, result.message
    single = solve(molality)
    same(evidence, f"halite/R4/{molality}/m_s", liquid_molality(result), liquid_molality(single), rtol=1e-8, atol=0.0)
    same(evidence, f"halite/R4/{molality}/n_s", result.solid_amounts[0], single.solid_amounts[0], rtol=1e-8, atol=0.0)
    assert result.solid_amounts[1] == 0.0
    same(evidence, f"halite/R4/{molality}/SI", result.solid_affinity_decades[1], -0.01 / math.log(10.0),
         rtol=0.0, atol=1e-9)


def actions(result: EquilibriumResult, molality: float, observables: list[SolvedStateObservable],
            directions: list[tuple[float, float, list[float]]], amount: Free | Pinned = Free()) -> list[float]:
    compiled = compile_problem(model(), problem(molality, amount))
    request = SolvedStateActionRequest(observables, [SolvedStateActionDirection(t, p, feed, []) for t, p, feed in directions])
    batch = solved_state_actions(compiled, result, request)
    assert all(item.action is not None for item in batch.results), [item.status for item in batch.results]
    return [item.action for item in batch.results if item.action is not None]


def test_free_solid_amount_label() -> None:
    """F10: the free halite amount has its own column, after the liquid's coordinates and before the multipliers."""
    compiled = compile_problem(model(), problem(6.5))
    labels = compiled.coordinate_labels()
    assert len(labels) == len(compiled.generic_point()) and labels[labels.index("ln eta[L]") + 1] == "n_solid[halite] / mol"


def test_present_branch_actions(evidence: Any) -> None:
    """F5: exact dm_s/dT and water-feed actions of order 1 and 2 against central differences of native solves."""
    center = solve(6.5)
    sodium, solid = SolvedStateObservable(Kind.PhaseComponentAmount, 0, 1), SolvedStateObservable(Kind.SolidAmount, 0)
    dm_dt, = actions(center, 6.5, [sodium], [(1.0, 0.0, [0.0, 0.0, 0.0])])
    h = 0.1
    fd = (liquid_molality(solve(6.5, temperature=T + h)) - liquid_molality(solve(6.5, temperature=T - h))) / (2 * h)
    same(evidence, "halite/F5/dm_dT", dm_dt, fd, rtol=1e-6, atol=0.0)
    water = [1.0, 0.0, 0.0]
    first = actions(center, 6.5, [sodium, solid], [(0.0, 0.0, water)])
    second = actions(center, 6.5, [sodium, solid], [(0.0, 0.0, water), (0.0, 0.0, water)])
    # Adding water w kg dissolves m_s w mol: the liquid molality and the solid's chemical potential stay fixed.
    mw = 1.0 / center.amounts[0] / center.mole_fractions[0]  # kg/mol from the feed's 1 kg of water
    same(evidence, "halite/F5/dn_Na_dn_w", first[0], liquid_molality(center) * mw, rtol=1e-6, atol=0.0)
    same(evidence, "halite/F5/dn_s_dn_w", first[1], -first[0], rtol=1e-12, atol=1e-14)
    for name, value in zip(("Na", "s"), second):
        same(evidence, f"halite/F5/second/{name}", value, 0.0, rtol=0.0, atol=1e-10)


# Document identity, active parameter (k_ij by flat pair indices) and its Held 2014 value.
def test_present_branch_parameter_actions(evidence: Any) -> None:
    """F5: exact dm_s/dtheta, including the solid's dC_s/dtheta, against central differences of rebuilt-model solves."""
    mixture = held(active=tuple(item for _, item, _ in PARAMETERS))
    center = solve_equilibrium(mixture, problem(6.5))
    assert center.success, center.message
    directions = [SolvedStateActionDirection(0.0, 0.0, [0.0] * 3, [float(j == k) for j in range(3)]) for k in range(3)]
    batches = solved_state_first_actions(compile_problem(mixture, problem(6.5)), center,
                                         [SolvedStateObservable(Kind.PhaseComponentAmount, 0, 1)], directions)
    for (identity, _, value), batch in zip(PARAMETERS, batches):
        exact = batch.results[0].action
        assert exact is not None, batch.results[0].status
        for step, rtol in ((1e-3, 1e-5), (1e-4, 1e-7), (1e-5, 1e-7)):
            h = step * max(1.0, abs(value))
            fd = (liquid_molality(solve_equilibrium(held((identity, h)), problem(6.5)))
                  - liquid_molality(solve_equilibrium(held((identity, -h)), problem(6.5)))) / (2 * h)
            same(evidence, f"halite/F5/dm_dtheta/{identity}/{step}", exact, fd, rtol=rtol, atol=0.0)


def test_halite_pressure_reference(evidence: Any) -> None:
    """F6: dg_s/dP = V_s exactly at fixed T; the transfer at P0 adds no ion partial molar volume."""
    center = solve(6.0, Pinned(0.0))
    observables = [SolvedStateObservable(Kind.SolidSaturationIndex, 0), SolvedStateObservable(Kind.PhaseLogActivity, 0, 1),
                   SolvedStateObservable(Kind.PhaseLogActivity, 0, 2)]
    d_index, d_sodium, d_chloride = actions(center, 6.0, observables, [(0.0, 1.0, [0.0, 0.0, 0.0])], Pinned(0.0))
    # ln 10 SI = sum_i nu_i ln a_i - ln K^rho(T, P0) - V_s (P - P0)/RT on a nonreacting liquid.
    same(evidence, "halite/F6/dg_dP", R * T * (d_sodium + d_chloride - math.log(10.0) * d_index), V_SOLID,
         rtol=1e-9, atol=0.0)
    h = 5.0e4
    fd = (solve(6.0, Pinned(0.0), pressure=P + h).solid_affinity_decades[0]
          - solve(6.0, Pinned(0.0), pressure=P - h).solid_affinity_decades[0]) / (2 * h)
    same(evidence, "halite/F6/dSI_dP", d_index, fd, rtol=1e-6, atol=0.0)


def test_solid_refusals() -> None:
    """A solid without its source pressure, or with a free intensive, is refused with a named cause."""
    unset = problem(6.5)
    assert unset.solids
    unset.solids[0].reference = ReactionReference(ReferenceSourceBasis.CommonMolalityInfiniteDilution)
    with pytest.raises(ValueError, match="reference_pressure_pa"):
        solve_equilibrium(model(), unset)
    free = problem(6.5)
    free.P = Free(P)
    with pytest.raises(ValueError, match="solids require fixed T and P"):
        solve_equilibrium(model(), free)


# Solubility as a fit observation: n_Na/n_w = m_s M_w in the liquid, the existing amount ratio with M_w in the value.


def solubility(molality: float, temperature: float = T, correlation: ReactionLogPolynomial = LAW,
               observed: float = 0.0) -> reg.Observation:
    return reg.observation(held_parameters(), "amount_ratio", problem(molality, temperature=temperature, correlation=correlation),
                           observed=observed, form="difference", scale=1e-3, phase="L", species=["sodium-cation"],
                           denominator_phase="L", denominator_species=["water"])


def ratio(result: EquilibriumResult) -> float:
    assert result.success, result.message
    return result.mole_fractions[1] / result.mole_fractions[0]


def test_solubility_observation(evidence: Any) -> None:
    """The saturated amount ratio equals the direct native solve at a 10 mol/kg feed."""
    prediction = reg.predict(model(), solubility(10.0))
    assert prediction.status == reg.ObservationStatus.Available, prediction.message
    assert prediction.value is not None
    same(evidence, "halite/solubility/observation", prediction.value, ratio(solve(10.0)), rtol=1e-12, atol=0.0)
    same(evidence, "halite/solubility/molality", prediction.value / MW, 6.29890460910619, rtol=1e-12, atol=0.0)


def test_solubility_jacobian(evidence: Any) -> None:
    """Exact EOS and solubility-product columns of the observation against central differences of native solves."""
    p = held_parameters()
    targets = (("dispersion_energy_over_k", "sodium-cation"), ("segment_diameter", "chloride-anion"), ("k_ij", ("chloride-anion", "water")))
    coordinates = [reg.coordinate(p, [(family, target, 1.0)], origin=value, scale=1.0)
                   for (family, target), (_, _, value) in zip(targets, PARAMETERS)]
    coordinates.append(reg.reaction_coordinate("halite", "a", origin=LAW.a, scale=1.0))
    evaluation = reg.differentiate(p, coordinates, [solubility(10.0)], optimizer=[0.0] * 4)
    assert evaluation.statuses == [reg.ObservationStatus.Available]

    def check(name: str, exact: float, move: Any, steps: tuple[tuple[float, float], ...]) -> None:
        for h, rtol in steps:
            fd = (ratio(move(h)) - ratio(move(-h))) / (2 * h)
            same(evidence, f"halite/solubility/jacobian/{name}/{h:.3g}", exact / MW, fd / MW, rtol=rtol, atol=0.0)

    for k, (identity, _, value) in enumerate(PARAMETERS):
        check(identity, evaluation.gradient[k], lambda h, identity=identity: solve_equilibrium(held((identity, h)), problem(10.0)),
              tuple((step * max(1.0, abs(value)), rtol) for step, rtol in ((1e-3, 1e-5), (1e-4, 1e-7), (1e-5, 1e-7))))
    check("a", evaluation.gradient[3], lambda h: solve_equilibrium(model(), problem(10.0, correlation=law(LAW.a + h))),
          ((1e-2, 1e-5), (1e-3, 1e-7), (1e-4, 1e-7)))


TEMPERATURES = (288.15, 298.15, 308.15)


def solubility_fit(feed: float, workers: int) -> Any:
    observed = [reg.predict(model(), solubility(10.0, t)).value for t in TEMPERATURES]
    rows = [solubility(feed, t, law(LAW.a + 0.05), y or 0.0) for t, y in zip(TEMPERATURES, observed)]
    return reg.fit(held_parameters(), [reg.reaction_coordinate("halite", "a", origin=LAW.a, scale=0.1)], rows,
                   controls=reg.FitControls(maximum_iterations=50, maximum_elapsed_time_seconds=120.0, workers=workers))


@pytest.mark.parametrize("workers", [1, 2])
def test_solubility_product_fit(evidence: Any, workers: int) -> None:
    """A manufactured three-temperature solubility fit recovers the law's a from a + 0.05, in process and in workers."""
    result = solubility_fit(10.0, workers)
    assert result.usable, result.message
    same(evidence, f"halite/solubility/fit/{workers}", result.physical[0], LAW.a, rtol=0.0, atol=1e-8)


def test_undersaturated_solubility_refused() -> None:
    """At 6.35 mol/kg and a + 0.05 halite is absent: the row is a named topology event, never the feed molality."""
    prediction = reg.predict(model(), solubility(6.35, correlation=law(LAW.a + 0.05)))
    assert prediction.status == reg.ObservationStatus.TopologyEvent and "solid halite is absent" in prediction.message
    result = solubility_fit(6.35, 1)
    assert not result.usable
    assert {(f.status, "halite" in f.message) for f in result.failures} == {(reg.ObservationStatus.TopologyEvent, True)}


@pytest.mark.parametrize("absent", [0, 1])
def test_resolved_polymorph_cost_inside_row_tolerance(absent: int) -> None:
    request = problem(7.5)
    first = request.solids[0]
    cheaper = dataclasses.replace(first, name="cheaper", correlation=law(LAW.a - 9e-11))
    request.solids = [first, cheaper] if absent == 0 else [cheaper, first]
    result = solve_equilibrium(model(), request)
    assert result.success, result.message
    assert result.solid_amounts[absent] == 0. and result.solid_amounts[1-absent] > 1.
    assert result.tied_with == [[], []]
    assert result.solid_classification_errors[absent] < -math.log(10.) * result.solid_affinity_decades[absent] < 1e-10
    feed = SolvedStateActionDirection(0., 0., [0., 1., 1.], [])
    reads = [SolvedStateObservable(Kind.SolidAmount, i) for i in (absent, 1-absent)]
    batch, = solved_state_first_actions(compile_problem(model(), request), result, reads, [feed])
    inactive, selected = batch.results
    assert inactive.status == selected.status == Status.Available
    assert inactive.action == 0. and selected.action is not None and abs(selected.action - 1.) <= 1e-10


def test_unresolved_absence_outside_row_tolerance() -> None:
    molality = liquid_molality(solve(6.5)) - 2.4e-10
    result = solve(molality)
    slack = -math.log(10.) * result.solid_affinity_decades[0]
    assert result.solid_amounts == [0.] and result.solid_weak == [True]
    assert 1e-10 < slack < result.solid_classification_errors[0]
    feed = SolvedStateActionDirection(0., 0., [0., 1., 1.], [])
    item = eq.derivative(model(), result, ("SolidAmount", "halite"), feed)
    assert item.status == Status.PhaseBoundaryNotDifferentiable and item.action is None


@pytest.mark.parametrize("crossing", ["identical", "entropy", "volume", "quadratic"])
def test_persistent_halite_tie(crossing: str) -> None:
    request = problem(7.5)
    first = request.solids[0]
    # Change d ln K/dT while fixing its value at T, or change V at P = P0.
    shifted = ReactionLogPolynomial(LAW.a - 1., LAW.b + T, LAW.c, LAW.d, T, 288.15, 308.15,
                                    "molality-infinite-dilution")
    if crossing == "quadratic":
        # Delta ln K = -0.001 (temperature - T)^2 has zero first derivative at the crossing.
        shifted = ReactionLogPolynomial(LAW.a - .001*T*T, LAW.b, LAW.c, LAW.d + .002*T, T,
                                        288.15, 308.15, LAW.standard_state_id, 0., -.001)
    copy = dataclasses.replace(first, name="copy", correlation=shifted if crossing in ("entropy", "quadratic") else LAW,
                               molar_volume_m3_per_mol=V_SOLID * (2 if crossing == "volume" else 1))
    request = dataclasses.replace(request, solids=[first, copy])
    center = solve_equilibrium(model(), request)
    assert center.success, center.message
    assert center.tied_with == [[], ["halite"]] and center.solid_weak == [False, False]
    assert center.solid_amounts[1] == center.solid_affinity_decades[1] == 0.0
    assert len(center.solid_classification_errors) == 2 and all(math.isfinite(x) and x > 0. for x in center.solid_classification_errors)
    assert abs(center.solid_amounts[0] - solve(7.5).solid_amounts[0]) <= 1e-10 * 7.5
    reads = [SolvedStateObservable(Kind.SolidAmount, i) for i in range(2)]
    feed = SolvedStateActionDirection(0., 0., [0., 1., 1.], [])
    change = SolvedStateActionDirection(0., 0., [0.] * 3, [])
    change.solid_log_k = [0., 1e-12]  # Classification is invariant to direction scaling.
    warm = SolvedStateActionDirection(1., 0., [0.] * 3, [])
    compress = SolvedStateActionDirection(0., 1., [0.] * 3, [])
    batches = solved_state_first_actions(compile_problem(model(), request), center, reads, [change, feed, warm, compress])
    for batch, breaks in zip(batches, (True, False, crossing in ("entropy", "quadratic"), crossing == "volume"), strict=True):
        for item in batch.results:
            assert item.status == (Status.PhaseBoundaryNotDifferentiable if breaks else Status.Available)
            if breaks:
                assert item.action is None
    slope = batches[1].results[0].action
    assert slope is not None and abs(slope - 1.) <= 1e-10
    assert batches[1].results[1].action == 0.


@pytest.mark.parametrize("scalar_k", [False, True], ids=["correlated_K", "scalar_K"])
def test_duplicate_incident_solid_family(scalar_k: bool) -> None:
    request = problem(liquid_molality(solve(6.5)), Pinned(0.))
    first = request.solids[0]
    if scalar_k:
        first = dataclasses.replace(first, correlation=None, equilibrium_constant=math.exp(LN_K))
    request = dataclasses.replace(request, solids=[first, dataclasses.replace(first, name="copy")])
    center = solve_equilibrium(model(), request)
    assert center.success, center.message
    salt = eq.BoundaryPath(SolvedStateActionDirection(0., 0., [0., 1., 1.], []))
    locator = eq.BoundaryControls(0., 0., [0., 1., 1.])
    event = eq.solid_boundary_actions(model(), center, ["halite", "copy"], salt,
                                      [("SolidAmount", i) for i in range(2)], locators=[locator])
    assert event.status == eq.BoundaryStatus.SimultaneousEvents, event.cause
    assert event.before.complete and not event.before.nonunique
    assert event.after.complete and event.after.nonunique and event.after.degenerate
    family, = event.after.families
    assert len(family.vertices) == 2 and len(family.null_space) == 1
    assert family.invariants == [[1., 1.]]
    assert abs(event.feed_scale * family.totals[0] - 1.) <= 1e-10
    for branch in event.after.branches:
        assert branch.actions is not None
        slopes = [item.action for item in branch.actions.results if item.action is not None]
        assert len(slopes) == 2 and abs(sum(slopes) - 1.) <= 1e-10 and slopes[1-branch.entering[0]] == 0.


def test_polymorph_crossing_needs_two_locators() -> None:
    request = problem(liquid_molality(solve(6.5)), Pinned(0.))
    first = request.solids[0]
    crossing = ReactionLogPolynomial(LAW.a - 1., LAW.b + T, LAW.c, LAW.d, T, 288.15, 308.15, LAW.standard_state_id)
    request.solids = [first, dataclasses.replace(first, name="copy", correlation=crossing)]
    center = solve_equilibrium(model(), request)
    assert center.success, center.message
    warm = eq.BoundaryPath(SolvedStateActionDirection(1., 0., [0.] * 3, []))
    salt = eq.BoundaryControls(0., 0., [0., 1., 1.])
    thermal = eq.BoundaryControls(1., 0., [0.] * 3)
    for locator in (salt, thermal):
        event = eq.solid_boundary_actions(model(), center, ["halite", "copy"], warm, locators=[locator])
        assert event.status != eq.BoundaryStatus.Transverse and event.cause == "missing_independent_solid_locators"
    event = eq.solid_boundary_actions(model(), center, ["halite", "copy"], warm, locators=[salt, thermal])
    assert event.status == eq.BoundaryStatus.Transverse, event.cause
    assert event.center_radii is not None and event.before.complete and event.after.complete


def test_solid_log_k_stationary_absent_side() -> None:
    center = solve(liquid_molality(solve(6.5)), Pinned(0.))
    change = SolvedStateActionDirection(0., 0., [0.] * 3, [])
    change.solid_log_k = [1.]
    locator = eq.BoundaryControls(0., 0., [0., 1., 1.])
    event = eq.solid_boundary_actions(model(), center, ["halite"], eq.BoundaryPath(change),
                                      [("SolidAmount", 0), ("PhaseAmount", 0), ("PhaseMolarDensity", 0)], locators=[locator])
    assert event.status == eq.BoundaryStatus.Transverse, event.cause
    absent, = event.after.branches
    assert absent.amount_slopes == [0.] and absent.dual_slopes == [1.]
    assert absent.path_rate is None and absent.actions is not None
    assert [item.action for item in absent.actions.results] == [0., 0., 0.]
