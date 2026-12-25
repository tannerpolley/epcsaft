"""Calcite in closed carbonate water, on a single Held electrolyte model.

The combined coefficients and explicit unlike-ion zeros are test declarations
from #369. The dilute PHREEQC comparison uses matched equilibrium constants
and two single-ion pH conventions in the separate release test.
"""
from functools import cache
from itertools import combinations
import json
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, regression
from epcsaft.equilibrium import (
    EquilibriumResult, Free, Molalities, NeutralReference, Phase, Pinned, Problem, Reaction, Saturated, Solid,
    SolvedStateActionDirection, derivative, reaction_activities, solid_activities, solve_equilibrium,
)
from tests.equilibrium.pitzer import LN10, REFERENCE, dissolution_law, ln_k
from tests.native_inputs import HALITE_P as P, HALITE_T as T, WATER_MOLAR_MASS as MW, same
from tests.packets import parameters_json

WATER, CALCIUM, BICARBONATE, CARBONATE, HYDRONIUM, HYDROXIDE = SPECIES = (
    "water", "calcium-cation", "bicarbonate-anion", "carbonate-anion", "hydronium-cation", "hydroxide-anion",
)
SODIUM, CHLORIDE = "sodium-cation", "chloride-anion"
MEA = parameters_json("mea-co2-h2o-nine-species-estimation", 5)

# pitzer.dat PHASES, Calcite, Vm = 36.9 cm³/mol. Appelo (2015), Ellis (1959)
# and Plummer and Busenberg (1982) are the database sources. Appelo Table 3
# A26 covers 283.15–333.15 K in NaCl at 1 atm. This fixture uses 298.15 K only.
CALCITE_COEFFICIENTS = (-237.04, -0.1077, 0.0, 102.25, 6.79e5, 0.0)
# pitzer.dat SOLUTION_SPECIES, H2O = OH- + H+ and CO3-2 + H+ = HCO3-.
LN_K_WATER = ln_k((293.29227, 0.1360833, -10576.913, -123.73158, 0.0, -6.996455e-5), T)
LN_K_HYDROLYSIS = LN_K_WATER + ln_k((107.8975, 0.03252849, -5151.79, -38.92561, 563713.9, 0.0), T)
LN_K_CALCITE = ln_k(CALCITE_COEFFICIENTS, T)
SATURATED_FEED = 1e-3
UNDERSATURATED_FEED = 1e-4


@cache
def calcite_parameters(salt: int, diameter_offset: float = 0.0) -> tuple[Parameters, float]:
    held = json.loads(parameters_json("held-2014-strategy2", 2).read_text())
    mea = json.loads(MEA.read_text())
    species = (*SPECIES, SODIUM, CHLORIDE) if salt else SPECIES
    borrowed = {BICARBONATE, CARBONATE, HYDRONIUM, HYDROXIDE}
    held["sources"] += mea["sources"]
    held["domains"] += mea["domains"]
    for component in mea["components"]:
        if component["component_id"] in borrowed:
            component["coefficients"] = [c for c in component["coefficients"]
                                         if c["family"] not in {"born_diameter", "solvation_factor"}]
            held["components"].append(component)
    for pair in mea["pairs"]:
        if {pair["component_id_a"], pair["component_id_b"]} <= borrowed | {WATER}:
            held["pairs"].append(pair)

    # Held consumes unlike-ion and water–ion terms. A missing consumed pair
    # is explicitly set to zero for this fixture.
    present = {frozenset((pair["component_id_a"], pair["component_id_b"])) for pair in held["pairs"]}
    cations, anions = {CALCIUM, HYDRONIUM, SODIUM}, {BICARBONATE, CARBONATE, HYDROXIDE, CHLORIDE}
    held["sources"].append({"source_id": "issue-369", "citation": "ePC-SAFT #369, lead amendments, slice C"})
    held["domains"].append({"domain_id": "calcite-test", "kind": "unknown"})
    for left, right in combinations(sorted(species), 2):
        pair_ids = frozenset((left, right))
        if pair_ids in present or pair_ids <= cations or pair_ids <= anions:
            continue
        held["pairs"].append({
            "component_id_a": left, "component_id_b": right,
            "coefficients": [{
                "family": "k_ij", "identity": f"pair/{left}/{right}/k_ij",
                "value": {"magnitude": 0.0, "unit": "dimensionless"},
                "provenance": {"source_id": "issue-369", "locator": "slice C explicit zero", "domain_id": "calcite-test"},
            }],
        })

    diameter = next(c for component in held["components"] if component["component_id"] == CALCIUM
                    for c in component["coefficients"] if c["family"] == "debye_huckel_diameter")
    center = float(diameter["value"]["magnitude"])
    diameter["value"]["magnitude"] = center + diameter_offset
    return Parameters.from_mapping(held, components=list(species)), center


def calcite_problem(feed: float, amount: Free | Pinned | Saturated, salt: int, *, hydrolysis: bool = True,
                    ln_k_offset: float = 0.0) -> Problem:
    a1, a2, a3, a4, a5, a6 = CALCITE_COEFFICIENTS
    calcite = Solid(
        "calcite", formula={CALCIUM: 1.0, CARBONATE: 1.0}, amount=amount, reference=REFERENCE,
        correlation=dissolution_law((a1 + ln_k_offset / LN10, a2, a3, a4, a5, a6), (T, T)),
        molar_volume_m3_per_mol=36.9e-6,
    )
    reactions = [Reaction({WATER: -2.0, HYDRONIUM: 1.0, HYDROXIDE: 1.0}, name="water ionization",
                          equilibrium_constant=math.exp(LN_K_WATER), reference=REFERENCE)]
    if hydrolysis:
        reactions.append(Reaction({CARBONATE: -1.0, WATER: -1.0, BICARBONATE: 1.0, HYDROXIDE: 1.0},
                                  name="carbonate hydrolysis", equilibrium_constant=math.exp(LN_K_HYDROLYSIS),
                                  reference=REFERENCE))
    ratios = {CALCIUM: 1.0, BICARBONATE: 1.0, CARBONATE: 1.0, HYDRONIUM: 2.0, HYDROXIDE: 1.0}
    feed_molalities = {CALCIUM: feed, CARBONATE: feed}
    if salt:
        ratios.update({SODIUM: 1.0, CHLORIDE: 1.0})
        feed_molalities.update({SODIUM: float(salt), CHLORIDE: float(salt)})
    return Problem(
        T=T, P=P, phases=[Phase("L", kind="liquid")], solids=[calcite], reactions=reactions,
        feed=Molalities(feed_molalities, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=NeutralReference(solvent=WATER, solute_molality_ratios=ratios,
                                           standard_molality_mol_per_kg=1.0),
    )


def solve(evidence: Any, label: str, model: Mixture, problem: Problem) -> EquilibriumResult:
    result = solve_equilibrium(model, problem)
    evidence.observe(label, message=result.message, mole_fractions=result.mole_fractions,
                     phase_amounts_mol=result.amounts, solid_amounts_mol=result.solid_amounts,
                     saturation_indices=result.solid_affinity_decades)
    assert result.success, result.message
    same(evidence, f"{label}/classified-residual", max(map(abs, result.classified_residuals)), 0.0, atol=1e-10, rtol=0)
    return result


def calcium_water_ratio(result: EquilibriumResult) -> float:
    return result.mole_fractions[1] / result.mole_fractions[0]


def calcite_equilibrium(evidence: Any, salt: int, branch: str) -> None:
    saturated = branch == "saturated"
    feed = SATURATED_FEED if saturated else UNDERSATURATED_FEED
    model = Mixture(calcite_parameters(salt)[0])
    problem = calcite_problem(feed, Pinned(0.0) if branch == "pinned" else Free(), salt)
    label = f"calcite/{salt}/{branch}"
    result = solve(evidence, label, model, problem)

    # reaction_activities evaluates the common molality species activities
    # from the returned phase state, including pure-liquid water.
    water, hydrolysis = reaction_activities(model, result)
    same(evidence, f"{label}/water-ionization", water.log_quotient, LN_K_WATER, atol=1e-9, rtol=0)
    same(evidence, f"{label}/carbonate-hydrolysis", hydrolysis.log_quotient, LN_K_HYDROLYSIS, atol=1e-9, rtol=0)
    _, ln_ca, _, ln_carbonate, *_ = water.species.log_activities
    assert ln_ca is not None and ln_carbonate is not None
    ln_product = ln_ca + ln_carbonate
    solid, = result.solid_amounts
    si, = result.solid_affinity_decades
    if saturated:
        assert solid > 0.0 and solid_activities(result) == [1.0]
        same(evidence, f"{label}/ln-ion-product", ln_product, LN_K_CALCITE, atol=1e-9, rtol=0)
        same(evidence, f"{label}/saturation-index", si, 0.0, atol=1e-10, rtol=0)
    else:
        assert solid == 0.0 and si < 0.0
        same(evidence, f"{label}/saturation-index", si, (ln_product - LN_K_CALCITE) / LN10, atol=1e-9, rtol=0)

    nw, ca, bicarbonate, carbonate, hydronium, hydroxide, *ions = [result.amounts[0] * x for x in result.mole_fractions]
    charge = 2 * ca - bicarbonate - 2 * carbonate + hydronium - hydroxide
    if salt:
        sodium, chloride = ions
        charge += sodium - chloride
        same(evidence, f"{label}/Na-balance", sodium, salt, atol=1e-10 * salt, rtol=0)
        same(evidence, f"{label}/Cl-balance", chloride, salt, atol=1e-10 * salt, rtol=0)
    # C6 specifies a 1e-9 identity limit for the brine. The dilute C1
    # witness uses the 1e-10 times component feed limit.
    solute_atol = 1e-9 if salt else 1e-10 * feed
    same(evidence, f"{label}/Ca-balance", ca + solid, feed, atol=solute_atol, rtol=0)
    same(evidence, f"{label}/C-balance", bicarbonate + carbonate + solid, feed, atol=solute_atol, rtol=0)
    same(evidence, f"{label}/charge-balance", charge, 0.0, atol=1e-10 * (2 * feed + salt), rtol=0)
    water_equivalent = nw + (bicarbonate + 3 * hydronium + hydroxide) / 2
    same(evidence, f"{label}/water-hydrogen-balance", water_equivalent, 1 / MW, atol=1e-10 / MW, rtol=0)


def test_calcite_saturation_and_balances(evidence: Any) -> None:
    calcite_equilibrium(evidence, 0, "saturated")


@pytest.mark.parametrize(("salt", "branch"), [
    (0, "undersaturated"), (0, "pinned"),
    *(pytest.param(1, branch, marks=pytest.mark.release) for branch in ("saturated", "undersaturated", "pinned")),
])
def test_calcite_complementarity(evidence: Any, salt: int, branch: str) -> None:
    calcite_equilibrium(evidence, salt, branch)


@pytest.mark.release
def test_calcite_solubility_with_and_without_hydrolysis(evidence: Any) -> None:
    model = Mixture(calcite_parameters(0)[0])
    results = [solve(evidence, f"calcite/hydrolysis/{enabled}", model,
                     calcite_problem(SATURATED_FEED, Free(), 0, hydrolysis=enabled)) for enabled in (True, False)]
    assert all(r.solid_amounts[0] > 0.0 for r in results)
    ratio = calcium_water_ratio(results[0]) / calcium_water_ratio(results[1])
    evidence.observe("calcite/hydrolysis/calcium-molality-ratio", model=ratio, lower_limit=1.5)
    assert ratio > 1.5


@pytest.mark.parametrize("feed", [UNDERSATURATED_FEED, SATURATED_FEED])
def test_calcite_hydrolysis_action(evidence: Any, feed: float) -> None:
    """Vary only carbonate hydrolysis ln K, holding the calcite dissolution law fixed."""
    model = Mixture(calcite_parameters(0)[0])
    present = feed == SATURATED_FEED
    observable = "SolidAmount" if present else "SolidSaturationIndex"
    label = f"calcite/hydrolysis/{observable}"

    def shifted(delta: float) -> EquilibriumResult:
        problem = calcite_problem(feed, Free(), 0)
        problem.reactions[1].equilibrium_constant = math.exp(LN_K_HYDROLYSIS + delta)
        state = solve(evidence, f"{label}/{delta}", model, problem)
        amount, si = state.solid_amounts[0], state.solid_affinity_decades[0]
        assert math.isfinite(amount) and math.isfinite(si)
        if present:
            assert amount > 0.0 and abs(si) <= 1e-10
        else:
            assert amount == 0.0 and si < 0.0
        return state

    direction = SolvedStateActionDirection(0.0, 0.0, [0.0] * len(SPECIES), [], [[0.0] * 4, [1.0, 0.0, 0.0, 0.0]])
    read = derivative(model, shifted(0.0), (observable, 0), direction)
    assert read.action is not None and math.isfinite(read.action), read.status
    slopes = []
    for step in (0.004, 0.002, 0.001):
        plus, minus = shifted(step), shifted(-step)
        change = (plus.solid_amounts[0] - minus.solid_amounts[0] if present
                  else plus.solid_affinity_decades[0] - minus.solid_affinity_decades[0])
        slopes.append(change / (2 * step))
        same(evidence, f"{label}/{step}/slope", read.action, slopes[-1], atol=0.0, rtol=1e-6)
    # Centered differences have O(h²) truncation. Require the extrapolate within the observed correction.
    correction = (slopes[2] - slopes[1]) / 3
    same(evidence, f"{label}/refined", read.action, slopes[2] + correction, atol=abs(correction), rtol=0.0)


@pytest.mark.release
def test_calcite_solubility_actions(evidence: Any) -> None:
    params, diameter = calcite_parameters(0)
    problem = calcite_problem(SATURATED_FEED, Free(), 0)
    law = problem.solids[0].correlation
    assert law is not None
    coordinates = [
        regression.coordinate(params, [("debye_huckel_diameter", CALCIUM, 1.0)], origin=diameter, scale=1.0),
        regression.reaction_coordinate("calcite", "a", origin=law.a, scale=1.0),
    ]
    observation = regression.observation(
        params, "amount_ratio", problem, observed=0.0, form="difference", scale=1e-6,
        phase="L", species=[CALCIUM], denominator_phase="L", denominator_species=[WATER],
    )
    evaluated = regression.differentiate(params, coordinates, [observation], optimizer=[0.0, 0.0])
    for index, (name, step) in enumerate((("calcium-debye-huckel-diameter", 1e-3), ("ln-K", 1e-3))):
        ratios = []
        for delta in (-step, step):
            shifted_params = calcite_parameters(0, delta)[0] if index == 0 else params
            shifted_problem = calcite_problem(SATURATED_FEED, Free(), 0, ln_k_offset=delta) if index == 1 else problem
            result = solve(evidence, f"calcite/action/{name}/{delta}", Mixture(shifted_params), shifted_problem)
            assert result.solid_amounts[0] > 0.0
            ratios.append(calcium_water_ratio(result))
        difference = (ratios[1] - ratios[0]) / (2 * step)
        same(evidence, f"calcite/action/{name}", evaluated.gradient[index], difference, atol=0, rtol=1e-6, step=step)
