"""Pure halite and sylvite equilibria on Held 2014 strategy 2 (#369 A and D, #473)."""

import math
from dataclasses import replace
from functools import cache
from typing import Any

import pytest

from epcsaft import Mixture, Parameters
from epcsaft.equilibrium import (
    Continuation,
    ContinuationStop,
    EquilibriumResult,
    Free,
    Molalities,
    NeutralReference,
    Phase,
    Pinned,
    Problem,
    ReactionLogPolynomial,
    Saturated,
    SolvedStateActionDirection,
    SolvedStateActionRequest,
    SolvedStateActionStatus as Status,
    SolvedStateObservable,
    SolvedStateObservableKind as Kind,
    compile_problem,
    continue_equilibrium,
    derivative,
    solid_activities,
    solve_equilibrium,
    solved_state_actions,
)
from tests.native_inputs import (
    HALITE_LAW, HALITE_P, HALITE_SPECIES, HALITE_T, WATER_MOLAR_MASS, halite_in_water, same, solid_from_packet,
)
from tests.packets import parameters_json

WATER, SODIUM, CHLORIDE = HALITE_SPECIES
POTASSIUM = "potassium-cation"
TERNARY = (WATER, SODIUM, POTASSIUM, CHLORIDE)
BINARY = (WATER, POTASSIUM, CHLORIDE)
INVARIANT_FEED = (8.0, 4.0)
LN10 = math.log(10.0)
ROW_LIMIT = 1e-10
LN_IAP_LIMIT = 1e-9
MOLALITY_RTOL = 1e-8
ACTION_RTOL = 1e-6
TEMPERATURE_STEP = 0.01  # K

SYLVITE = solid_from_packet("phreeqc-sylvite", 1, "sylvite")
assert SYLVITE.correlation is not None
SYLVITE_LAW = SYLVITE.correlation


@cache
def mixture(species: tuple[str, ...]) -> Mixture:
    packet = parameters_json("held-2014-strategy2", 2)
    return Mixture(Parameters.from_json(packet, components=list(species)))


def problem(temperature: float, nacl: float, kcl: float, sylvite_amount: Free | Pinned | Saturated = Free()) -> Problem:
    feed = {POTASSIUM: kcl, CHLORIDE: nacl + kcl}
    ratios = {POTASSIUM: 1.0, CHLORIDE: 1.0}
    solids = []
    if nacl:
        feed[SODIUM] = nacl
        ratios = {SODIUM: 1.0, POTASSIUM: 1.0, CHLORIDE: 2.0}
        solids.append(halite_in_water(nacl).solids[0])
    solids.append(replace(SYLVITE, amount=sylvite_amount))
    return Problem(
        T=temperature,
        P=HALITE_P,
        phases=[Phase("L", kind="liquid")],
        solids=solids,
        feed=Molalities(feed, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=NeutralReference(
            solvent=WATER, solute_molality_ratios=ratios, standard_molality_mol_per_kg=1.0,
        ),
    )


def liquid_amounts(result: EquilibriumResult) -> list[float]:
    return [result.amounts[0] * x for x in result.mole_fractions]


def liquid_molalities(result: EquilibriumResult) -> list[float]:
    water, *ions = result.mole_fractions
    return [0.0, *(x / (water * WATER_MOLAR_MASS) for x in ions)]


def record_solution(evidence: Any, label: str, request: Problem, result: EquilibriumResult) -> None:
    evidence.observe(
        f"{label}/solve", feed=None if request.feed is None else request.feed.values, temperature_k=request.T,
        success=result.success, message=result.message, phase_amounts=result.amounts,
        mole_fractions=result.mole_fractions, solid_amounts=result.solid_amounts,
        saturation_indices=result.solid_affinity_decades, classified_residuals=result.classified_residuals,
    )
    assert result.success, result.message
    same(evidence, f"{label}/classified-residual", max(map(abs, result.classified_residuals)), 0.0,
         atol=ROW_LIMIT, rtol=0.0)


def solve(model: Mixture, request: Problem, evidence: Any, label: str) -> EquilibriumResult:
    result = solve_equilibrium(model, request)
    record_solution(evidence, label, request, result)
    return result


def present(evidence: Any, label: str, result: EquilibriumResult, index: int) -> None:
    assert result.solid_amounts[index] > 0.0
    assert solid_activities(result)[index] == 1.0
    same(evidence, f"{label}/SI", result.solid_affinity_decades[index], 0.0, atol=ROW_LIMIT, rtol=0.0)


def saturation(
    evidence: Any, label: str, model: Mixture, result: EquilibriumResult, temperature: float, cation: str,
    law: ReactionLogPolynomial,
) -> None:
    molalities = liquid_molalities(result)
    cation_index = model.component_ids.index(cation)
    chloride_index = model.component_ids.index(CHLORIDE)
    ref = model.reference(
        temperature, HALITE_P, solvent_fractions=[1.0] + [0.0] * (len(molalities) - 1),
        ions=(cation, CHLORIDE), stoichiometry=(1, 1),
    )
    m_cation, m_chloride = molalities[cation_index], molalities[chloride_index]
    gamma = ref.activity(m_cation, solute_molalities=molalities).mean_ionic_molality_scale
    ln_iap = math.log(m_cation * m_chloride * gamma**2)
    t = temperature
    ln_k = law.a + law.b / t + law.c * math.log(t / law.reference_temperature) + law.d * t + law.e / t**2 + law.f * t**2
    same(evidence, f"{label}/ln-ion-product-minus-ln-K", ln_iap - ln_k, 0.0, atol=LN_IAP_LIMIT, rtol=0.0,
         ln_iap=ln_iap, ln_k=ln_k, gamma=gamma, molalities=molalities)


@pytest.fixture(scope="module")
def invariant() -> tuple[Problem, EquilibriumResult]:
    request = problem(HALITE_T, *INVARIANT_FEED)
    return request, solve_equilibrium(mixture(TERNARY), request)


@pytest.mark.parametrize("temperature", [288.15, 298.15, 323.15])
def test_phreeqc_invariant(evidence: Any, temperature: float) -> None:
    model = mixture(TERNARY)
    halite = solid_from_packet("phreeqc-halite", 1, "halite")
    assert halite.correlation is not None
    request = replace(problem(temperature, *INVARIANT_FEED), solids=[halite, SYLVITE])
    label = f"halite-sylvite/phreeqc/{temperature}"
    result = solve(model, request, evidence, label)
    for index, (name, cation, law) in enumerate((
        ("halite", SODIUM, halite.correlation), ("sylvite", POTASSIUM, SYLVITE_LAW),
    )):
        present(evidence, f"{label}/{name}", result, index)
        saturation(evidence, f"{label}/{name}", model, result, temperature, cation, law)


def test_halite_sylvite_invariant(evidence: Any, invariant: tuple[Problem, EquilibriumResult]) -> None:
    _, reference = invariant
    assert reference.success, reference.message
    model = mixture(TERNARY)
    invariant_molalities = liquid_molalities(reference)
    for nacl, kcl in ((7.0, 3.0), (9.0, 5.0)):
        label = f"halite-sylvite/invariant/{nacl:g}-{kcl:g}"
        result = solve(model, problem(HALITE_T, nacl, kcl), evidence, label)
        for index, (solid, cation, law) in enumerate((
            ("halite", SODIUM, HALITE_LAW), ("sylvite", POTASSIUM, SYLVITE_LAW),
        )):
            present(evidence, f"{label}/{solid}", result, index)
            saturation(evidence, f"{label}/{solid}", model, result, HALITE_T, cation, law)
        water, sodium, potassium, chloride = liquid_amounts(result)
        halite, sylvite = result.solid_amounts
        for species, total, feed in zip(
            TERNARY,
            (water, sodium + halite, potassium + sylvite, chloride + halite + sylvite),
            (1.0 / WATER_MOLAR_MASS, nacl, kcl, nacl + kcl),
        ):
            same(evidence, f"{label}/balance/{species}", total, feed, rtol=0.0, atol=ROW_LIMIT * feed)
        check_invariant_molalities(evidence, label, result, invariant_molalities)


def check_invariant_molalities(
    evidence: Any, label: str, result: EquilibriumResult, invariant_molalities: list[float],
) -> None:
    for species, actual, expected in zip(TERNARY[1:], liquid_molalities(result)[1:], invariant_molalities[1:]):
        same(evidence, f"{label}/molality/{species}", actual, expected, rtol=MOLALITY_RTOL)


@pytest.mark.release
@pytest.mark.parametrize(("kcl", "relative_offset", "sylvite_present"), [
    (1.0, 0.0, False),
    pytest.param(None, -1e-6, False, id="below-appearance"),
    pytest.param(None, 1e-6, True, id="above-appearance"),
    (2.0, 0.0, True),
    (3.0, 0.0, True),
])
def test_sylvite_appearance(
    evidence: Any, invariant: tuple[Problem, EquilibriumResult], kcl: float | None,
    relative_offset: float, sylvite_present: bool,
) -> None:
    _, reference = invariant
    assert reference.success, reference.message
    invariant_molalities = liquid_molalities(reference)
    if kcl is None:
        kcl = invariant_molalities[2] * (1.0 + relative_offset)  # 1 kg of water in liquid and feed
    model = mixture(TERNARY)
    label = f"halite-sylvite/appearance/{kcl:.10g}"
    result = solve(model, problem(HALITE_T, INVARIANT_FEED[0], kcl), evidence, label)
    present(evidence, f"{label}/halite", result, 0)
    saturation(evidence, f"{label}/halite", model, result, HALITE_T, SODIUM, HALITE_LAW)
    if sylvite_present:
        present(evidence, f"{label}/sylvite", result, 1)
        saturation(evidence, f"{label}/sylvite", model, result, HALITE_T, POTASSIUM, SYLVITE_LAW)
        check_invariant_molalities(evidence, label, result, invariant_molalities)
    else:
        assert result.solid_amounts[1] == 0.0
        assert solid_activities(result)[1] is None
        assert math.isfinite(result.solid_affinity_decades[1]) and result.solid_affinity_decades[1] < 0.0
    same(evidence, f"{label}/balance/potassium", liquid_amounts(result)[2] + result.solid_amounts[1],
         kcl, rtol=0.0, atol=ROW_LIMIT * kcl)


def actions(
    model: Mixture, request: Problem, result: EquilibriumResult, observables: list[SolvedStateObservable],
    direction: SolvedStateActionDirection,
) -> list[float]:
    batch = solved_state_actions(compile_problem(model, request), result, SolvedStateActionRequest(observables, [direction]))
    assert all(item.action is not None for item in batch.results), [item.status for item in batch.results]
    return [item.action for item in batch.results if item.action is not None]


@pytest.mark.release
def test_halite_sylvite_actions(evidence: Any, invariant: tuple[Problem, EquilibriumResult]) -> None:
    request, center = invariant
    assert center.success, center.message
    model = mixture(TERNARY)
    amounts = [SolvedStateObservable(Kind.PhaseComponentAmount, 0, i) for i in range(len(TERNARY))]
    solids = [SolvedStateObservable(Kind.SolidAmount, i) for i in range(2)]
    exact = actions(model, request, center, amounts + solids, SolvedStateActionDirection(0.0, 0.0, [0, 1, 0, 1], []))
    for name, value, expected in zip((*TERNARY, "halite", "sylvite"), exact, (0.0, 0.0, 0.0, 0.0, 1.0, 0.0)):
        same(evidence, f"halite-sylvite/lever-rule/{name}", value, expected, rtol=0.0, atol=ROW_LIMIT)

    direction = SolvedStateActionDirection(1.0, 0.0, [0.0] * len(TERNARY), [])
    exact = actions(model, request, center, amounts[1:3], direction)
    # There is 1 kg of liquid water and neither solid contains water, so dn_i/dT = dm_i/dT numerically.
    # The Ready review compared 0.1 K with 0.01 K to check central-difference truncation.
    h = TEMPERATURE_STEP
    lower, upper = [
        solve(model, problem(t, *INVARIANT_FEED), evidence, f"halite-sylvite/temperature/{t:.2f}")
        for t in (HALITE_T - h, HALITE_T + h)
    ]
    assert all(amount > 0.0 for result in (lower, upper) for amount in result.solid_amounts)
    for index, value in enumerate(exact, 1):
        central = (liquid_molalities(upper)[index] - liquid_molalities(lower)[index]) / (2.0 * h)
        same(evidence, f"halite-sylvite/dm_dT/{TERNARY[index]}", value, central, rtol=ACTION_RTOL, step_k=h)


@pytest.mark.release
@pytest.mark.parametrize("temperature", [283.15, 363.15])
def test_sylvite_saturation(evidence: Any, temperature: float) -> None:
    """The Held 298.15 K coefficients are carried outside their reported temperature domain."""
    model = mixture(BINARY)
    label = f"sylvite/saturation/{temperature}"
    result = solve(model, problem(temperature, 0.0, 9.0), evidence, label)
    present(evidence, label, result, 0)
    saturation(evidence, label, model, result, temperature, POTASSIUM, SYLVITE_LAW)


@pytest.mark.release
@pytest.mark.parametrize(("first", "last"), [(283.15, 363.15), (363.15, 283.15)])
def test_sylvite_solubility_line(evidence: Any, first: float, last: float) -> None:
    """Trace zero-amount saturation and recover the fixed-T excess-feed solutions (#473 F-P5.3)."""
    model = mixture(BINARY)
    label = f"sylvite/line/{first}-{last}"

    def excess(temperature: float, name: str) -> float:
        result = solve(model, problem(temperature, 0.0, 9.0), evidence, name)
        present(evidence, name, result, 0)
        return liquid_molalities(result)[1]

    def line(kcl: float) -> Problem:
        # Both ends use the starting guess. Only the feed lever specifies the target.
        return replace(problem(first, 0.0, kcl, Saturated()), T=Free(first))

    start, target = (excess(t, f"{label}/endpoint/{t}") for t in (first, last))
    seed = solve(model, problem(first, 0.0, start, Pinned(0.0)), evidence, f"{label}/seed")
    controls = Continuation(
        parameterization="arclength", initial_axis="lever:0", initial_step=0.05, minimum_step=1e-6,
        maximum_step=0.05, max_steps=600, max_retries_per_step=10, resolution=1e-6,
        temperature_bounds=(273.15, 373.15), pressure_bounds=(1e4, 1e7),
    )
    path = continue_equilibrium(model, line(start), line(target), controls, start_result=seed)
    evidence.observe(f"{label}/path", **path.to_dict())
    assert path.success and path.stop == ContinuationStop.reached_target, path.message
    assert not path.events and all(a.searches == a.trials == 0 for a in path.attempt_log)
    states = path.states
    same(evidence, f"{label}/first-T", states[0].temperature, first, rtol=1e-10)
    same(evidence, f"{label}/last-T", states[-1].temperature, last, rtol=1e-10)
    temperatures = []
    for i, (state, lever) in enumerate(zip(states, path.path_values, strict=True)):
        point = f"{label}/{i}"
        t = state.temperature
        assert t is not None
        temperatures.append(t)
        assert state.solid_amounts == [0.0]
        same(evidence, f"{point}/SI", state.solid_affinity_decades[0], 0.0, atol=ROW_LIMIT, rtol=0.0)
        molality = liquid_molalities(state)[1]
        same(evidence, f"{point}/feed", molality, start + lever * (target - start), rtol=ROW_LIMIT)
        saturation(evidence, point, model, state, t, POTASSIUM, SYLVITE_LAW)
        same(evidence, f"{point}/molality", molality, excess(t, f"{point}/cold"), rtol=1e-10)
    assert any(min(first, last) < t < max(first, last) for t in temperatures[1:-1])
    assert all((b - a) * (last - first) > 0 for a, b in zip(temperatures, temperatures[1:]))


@pytest.mark.release
def test_sylvite_saturated_actions(evidence: Any) -> None:
    model = mixture(BINARY)
    t = 323.15
    excess = solve(model, problem(t, 0., 9.), evidence, "sylvite/excess")
    present(evidence, "sylvite/excess", excess, 0)
    molality = liquid_molalities(excess)[1]
    pinned = solve(model, problem(t, 0., molality, Pinned(0.)), evidence, "sylvite/pinned")
    start = solve(model, problem(320.15, 0., molality, Pinned(0.)), evidence, "sylvite/start")
    request = replace(problem(t, 0., molality, Saturated()), T=Free(320.15))
    result = solve_equilibrium(model, request, start=start)
    assert result.success, result.message
    assert result.temperature == pytest.approx(t, rel=1e-10)
    compiled = compile_problem(model, request)
    pair = SolvedStateActionDirection(0., 0., [0., 1., 1.], [])
    pressure = SolvedStateActionDirection(0., 1., [0., 0., 0.], [])
    si = ("SolidSaturationIndex", "sylvite")
    si_t = derivative(model, pinned, si, "temperature_k").action
    assert si_t is not None
    obs = SolvedStateObservable(Kind.Temperature)
    for label, direction in (("pair", pair), ("pressure", pressure)):
        si_q = derivative(model, pinned, si, direction).action
        assert si_q is not None
        dt = derivative(model, result, "Temperature", direction).action
        assert dt is not None and dt == pytest.approx(-si_q / si_t, rel=1e-10, abs=1e-12)
        assert derivative(model, result, "Temperature", direction, compiled=compiled).action == dt
        batch = solved_state_actions(compiled, result, SolvedStateActionRequest([obs], [direction]))
        diag = batch.diagnostics
        evidence.observe(f"sylvite/action/{label}", dt=dt, rank=diag.rank, condition=diag.condition_estimate,
                         backward_error=diag.maximum_linear_residual)
        assert diag.rank == diag.state_dimension
        if direction is pair:
            # The feed contains 1 kg water, so dn_K/dT equals dm_K/dT numerically.
            dm = derivative(model, excess, ("PhaseComponentAmount", 0, POTASSIUM), "temperature_k").action
            assert dm is not None and dt * dm == pytest.approx(1., rel=1e-10)

    ion = derivative(model, result, "Temperature", ("feed_amounts_mol", POTASSIUM))
    assert ion.status == Status.IonicInsertion and ion.action is None
    with pytest.raises(ValueError, match="free temperature is a solved output"):
        derivative(model, result, "Temperature", "temperature_k")
    for directions in ([pair, pressure], [pair, pair, pressure]):
        item, = solved_state_actions(compiled, result, SolvedStateActionRequest([obs], directions)).results
        assert item.status == Status.EnergyOrderUnavailable and item.action is None
        assert item.value == result.temperature


@pytest.mark.release
@pytest.mark.parametrize(("amount", "kind"), [
    (Free(), Kind.PhaseComponentAmount), (Pinned(0.0), Kind.SolidSaturationIndex),
], ids=["saturated-molality", "pinned-saturation-index"])
def test_sylvite_temperature_action(evidence: Any, amount: Free | Pinned, kind: Kind) -> None:
    model = mixture(BINARY)
    t, h = 363.15, TEMPERATURE_STEP
    request = problem(t, 0.0, 9.0, amount)
    label = f"sylvite/temperature/{kind}"
    center = solve(model, request, evidence, f"{label}/{t}")
    lower, upper = [
        solve(model, problem(temp, 0.0, 9.0, amount), evidence, f"{label}/{temp:.2f}")
        for temp in (t - h, t + h)
    ]
    if kind == Kind.PhaseComponentAmount:
        observable = SolvedStateObservable(kind, 0, 1)
        for result in (center, lower, upper):
            assert result.solid_amounts[0] > 0.0
        central = (liquid_molalities(upper)[1] - liquid_molalities(lower)[1]) / (2.0 * h)
    else:
        observable = SolvedStateObservable(kind, 0)
        for result in (center, lower, upper):
            assert result.solid_amounts[0] == 0.0
        central = (upper.solid_affinity_decades[0] - lower.solid_affinity_decades[0]) / (2.0 * h)
    direction = SolvedStateActionDirection(1.0, 0.0, [0.0] * len(BINARY), [])
    exact, = actions(model, request, center, [observable], direction)
    same(evidence, f"{label}/action", exact, central, rtol=ACTION_RTOL, step_k=h)


def test_dependent_double_salt(invariant: tuple[Problem, EquilibriumResult]) -> None:
    request, reference = invariant
    halite, sylvite = request.solids
    # At the source pressure the manufactured double salt is the sum
    # of the two crystal Gibbs energies. Its balance column is their sum.
    def ln_k(law: ReactionLogPolynomial) -> float:
        t = HALITE_T
        return float(law.a + law.b/t + law.c*math.log(t/law.reference_temperature) + law.d*t + law.e/t**2 + law.f*t**2)

    law = ReactionLogPolynomial(ln_k(HALITE_LAW) + ln_k(SYLVITE_LAW), 0., 0., 0., HALITE_T,
                                288.15, 308.15, "molality-infinite-dilution")
    double = replace(halite, name="double", formula={SODIUM: 1., POTASSIUM: 1., CHLORIDE: 2.}, correlation=law,
                     molar_volume_m3_per_mol=halite.molar_volume_m3_per_mol + sylvite.molar_volume_m3_per_mol)
    result = solve_equilibrium(mixture(TERNARY), replace(request, solids=[halite, sylvite, double]))
    assert result.success, result.message
    assert result.solid_amounts[2] == 0 and result.tied_with[2] == ["halite", "sylvite"]
    for actual, expected in zip(result.solid_amounts[:2], reference.solid_amounts, strict=True):
        assert math.isfinite(actual) and math.isfinite(expected) and abs(actual - expected) <= 1e-10 * max(1., abs(expected))


def corner_event(request: Problem, rate: tuple[float, float], weak: list[int]) -> Any:
    from epcsaft import equilibrium as eq

    pinned = replace(request, solids=[replace(s, amount=Pinned(0.)) if i in weak else s
                                      for i, s in enumerate(request.solids)])
    model = mixture(TERNARY)
    center = solve_equilibrium(model, pinned)
    assert center.success, center.message
    path = eq.BoundaryPath(SolvedStateActionDirection(0., 0., [0., *rate, sum(rate)], []))
    locators = [eq.BoundaryControls(0., 0., [0., float(i == 0), float(i == 1), 1.]) for i in weak]
    event = eq.solid_boundary_actions(model, center, [pinned.solids[i].name for i in weak], path,
                                      [("SolidAmount", i) for i in range(2)], locators=locators)
    assert event.status == eq.BoundaryStatus.Transverse, event.cause
    assert event.center_radii is not None
    assert event.weak_solid_names == [pinned.solids[i].name for i in weak]
    assert event.before.complete and event.after.complete
    assert len(event.before.branches) == len(event.after.branches) == 1
    return event


@pytest.mark.parametrize("rate,entering", [((1., 1.), [0, 1]), ((1., -1.), [0]), ((-1., 1.), [1]), ((-1., -1.), [])])
def test_incident_corner_sectors(invariant: tuple[Problem, EquilibriumResult], rate: tuple[float, float], entering: list[int]) -> None:
    _, na, k, _ = liquid_molalities(invariant[1])
    event = corner_event(problem(HALITE_T, na, k), rate, [0, 1])
    assert event.after.branches[0].entering == entering
    for side, sign in ((event.before, -1), (event.after, 1)):
        branch, = side.branches
        assert branch.actions is not None and not side.nonunique and not side.degenerate
        slopes = [item.action for item in branch.actions.results]
        for i in range(2):
            assert abs(slopes[i] - event.feed_scale * branch.amount_slopes[i]) <= 1e-10
            dual = event.forcing_h[i] + sum(x*y for x, y in zip(event.reduced_matrix_m[i], branch.amount_slopes, strict=True))
            assert abs(dual - branch.dual_slopes[i]) <= 1e-10
            assert sign * (branch.amount_slopes[i] if i in branch.entering else dual) > branch.slope_errors[i]
        # Each one-sided chord is a new, fully free cold solve. Linear
        # extrapolation cancels the first-order curvature of the chord.
        chords = []
        for step in (1e-3, 5e-4, 2.5e-4):
            h = sign * step
            fresh = solve_equilibrium(mixture(TERNARY), problem(HALITE_T, na + h*rate[0], k + h*rate[1]))
            assert fresh.success, fresh.message
            assert [i for i, x in enumerate(fresh.solid_amounts) if x > 0] == branch.entering
            chords.append([x/h for x in fresh.solid_amounts])
        for i in range(2):
            fine = 2*chords[2][i] - chords[1][i]
            coarse = 2*chords[1][i] - chords[0][i]
            assert abs(fine - slopes[i]) <= abs(fine - coarse) + ROW_LIMIT / 2.5e-4


@pytest.mark.parametrize("weak", [0, 1])
def test_incident_edge_slopes(invariant: tuple[Problem, EquilibriumResult], weak: int) -> None:
    _, na, k, _ = liquid_molalities(invariant[1])
    feed = [na, k]
    feed[1-weak] += 1.
    rate = (float(weak == 0), float(weak == 1))
    event = corner_event(problem(HALITE_T, feed[0], feed[1]), rate, [weak])
    for side, sign in ((event.before, -1), (event.after, 1)):
        branch, = side.branches
        assert branch.actions is not None
        assert abs(branch.actions.results[weak].action - float(sign > 0)) <= 1e-10
        for step in (1e-3, 5e-4, 2.5e-4):
            moved = feed.copy()
            moved[weak] += sign * step
            fresh = solve_equilibrium(mixture(TERNARY), problem(HALITE_T, moved[0], moved[1]))
            assert fresh.success, fresh.message
            assert abs(fresh.solid_amounts[weak] - sign * step * branch.actions.results[weak].action) <= ROW_LIMIT


@pytest.mark.parametrize("feed", [(1., 0.), (0., 1.)])
def test_invariant_composition_and_lever_rule(invariant: tuple[Problem, EquilibriumResult], feed: tuple[float, float]) -> None:
    request, center = invariant
    liquid = [SolvedStateObservable(Kind.PhaseMoleFraction, 0, i) for i in range(len(TERNARY))]
    solids = [SolvedStateObservable(Kind.SolidAmount, i) for i in range(2)]
    path = SolvedStateActionDirection(0., 0., [0., *feed, 1.], [])
    slopes = actions(mixture(TERNARY), request, center, liquid + solids, path)
    for actual, expected in zip(slopes, [0.] * len(TERNARY) + list(feed), strict=True):
        assert math.isfinite(actual) and abs(actual - expected) <= 1e-10


def test_dependent_corner_locators(invariant: tuple[Problem, EquilibriumResult]) -> None:
    from epcsaft import equilibrium as eq

    _, na, k, _ = liquid_molalities(invariant[1])
    request = problem(HALITE_T, na, k)
    request = replace(request, solids=[replace(s, amount=Pinned(0.)) for s in request.solids])
    model = mixture(TERNARY)
    center = solve_equilibrium(model, request)
    assert center.success
    path = eq.BoundaryPath(SolvedStateActionDirection(0., 0., [0., 1., 0., 1.], []))
    locator = eq.BoundaryControls(0., 0., [0., 1., 0., 1.])
    event = eq.solid_boundary_actions(model, center, ["halite", "sylvite"], path, locators=[locator, locator])
    assert event.status == eq.BoundaryStatus.SingularJacobian and event.cause == "singular_locator"
