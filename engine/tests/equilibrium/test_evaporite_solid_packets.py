"""Formula-unit dissolution from the pinned PHREEQC Pitzer database."""

import json
import math
from dataclasses import dataclass, replace
from functools import cache
from typing import Any

import pytest

from epcsaft import Mixture, ParameterError, Parameters
from epcsaft.equilibrium import (
    EquilibriumResult,
    Molalities,
    NeutralReference,
    Phase,
    Pinned,
    Problem,
    ReactionLogPolynomial,
    Solid,
    SolvedStateActionDirection,
    SolvedStateObservable,
    SolvedStateObservableKind,
    reaction_activities,
    solve_equilibrium,
)
from tests.equilibrium.pitzer import LN10
from tests.equilibrium.test_calcite import (
    CARBONATE,
    SATURATED_FEED,
    UNDERSATURATED_FEED,
    calcite_parameters,
    calcite_problem,
)
from tests.equilibrium.test_halite_sylvite import (
    CHLORIDE,
    INVARIANT_FEED,
    LN_IAP_LIMIT,
    POTASSIUM,
    ROW_LIMIT,
    SODIUM,
    SYLVITE_LAW,
    TERNARY,
    WATER,
    actions,
    liquid_amounts,
    mixture,
    present,
    problem,
    saturation,
    solve,
)
from tests.native_inputs import HALITE_LAW
from tests.native_inputs import HALITE_P as P
from tests.native_inputs import HALITE_T as T
from tests.native_inputs import WATER_MOLAR_MASS as MW
from tests.native_inputs import same, solid_from_packet
from tests.packets import parameters_json

CALCIUM = "calcium-cation"
MAGNESIUM = "magnesium-cation"
SULFATE = "sulfate-anion"


@dataclass(frozen=True)
class Case:
    family: str
    solid: str
    ions: tuple[str, str]
    counts: tuple[int, int]
    water: int
    liquid_packet: tuple[str, int]
    temperature: float
    dilute_feed: float
    concentrated_feed: float

    @property
    def packet(self) -> str:
        return f"phreeqc-{self.family}"


HELD_2014 = ("held-2014-strategy2", 2)
HELD_2008 = ("held-cameretti-sadowski-2008", 4)
CASES = (
    Case("sylvite", "sylvite", (POTASSIUM, CHLORIDE), (1, 1), 0, HELD_2014, T, 1.0, 9.0),
    Case("bischofite", "bischofite", (MAGNESIUM, CHLORIDE), (1, 2), 6, HELD_2008, T, 1.0, 7.0),
    Case("calcium-sulfates", "gypsum", (CALCIUM, SULFATE), (1, 1), 2, HELD_2008, T, 0.001, 0.1),
    Case("calcium-sulfates", "anhydrite", (CALCIUM, SULFATE), (1, 1), 0, HELD_2008, 308.15, 0.001, 0.1),
    Case("calcite", "calcite", (CALCIUM, CARBONATE), (1, 1), 0, HELD_2014, T, UNDERSATURATED_FEED, SATURATED_FEED),
    Case("sodium-sulfates", "mirabilite", (SODIUM, SULFATE), (2, 1), 10, HELD_2008, T, 0.1, 3.0),
    Case("sodium-sulfates", "thenardite", (SODIUM, SULFATE), (2, 1), 0, HELD_2008, 308.15, 0.1, 4.0),
)


@cache
def liquid(case: Case) -> Mixture:
    if case.solid == "calcite":
        return Mixture(calcite_parameters(0)[0])
    return Mixture(Parameters.from_json(parameters_json(*case.liquid_packet), components=(WATER, *case.ions)))


def request(case: Case, solid: Solid, temperature: float, feed: float) -> Problem:
    if case.solid == "calcite":
        return replace(calcite_problem(feed, solid.amount, 0), T=temperature, solids=[solid])
    ratios = dict(zip(case.ions, case.counts))
    return Problem(
        T=temperature, P=P, phases=[Phase("L", kind="liquid")], solids=[solid],
        feed=Molalities({ion: count * feed for ion, count in ratios.items()}, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=NeutralReference(solvent=WATER, solute_molality_ratios=ratios,
                                           standard_molality_mol_per_kg=1.0),
    )


def phase_source(case: Case) -> dict[str, Any]:
    source = parameters_json(case.packet, 1).parents[1] / "sources/source-locators.json"
    document = json.loads(source.read_text())
    return dict(document["phreeqc-pitzer"]["phases"][case.solid])


def source_terms(source: dict[str, Any], temperature: float) -> tuple[tuple[float, ...], tuple[float, ...]]:
    coefficients = tuple(map(float, source["log10_K_coefficients_A1_through_A6"]))
    a1, a2, a3, a4, a5, a6 = coefficients + (0.0,) * (6 - len(coefficients))
    t = temperature
    return (
        (a1, a2 * t, a3 / t, a4 * math.log10(t), a5 / t**2, a6 * t**2),
        (a2, -a3 / t**2, a4 / (LN10 * t), -2 * a5 / t**3, 2 * a6 * t),
    )


@pytest.mark.parametrize("case", CASES, ids=[case.solid for case in CASES])
def test_native_dissolution_law(case: Case, evidence: Any) -> None:
    solid = solid_from_packet(case.packet, 1, case.solid)
    law = solid.correlation
    assert law is not None
    source = phase_source(case)
    expected_formula = dict(zip(case.ions, case.counts))
    if case.water:
        expected_formula[WATER] = case.water
    assert solid.formula == expected_formula
    assert list(solid.formula) == [entry["component_id"] for entry in source["aqueous_products"]]
    assert solid.reference.reference_pressure_pa == P
    assert solid.molar_volume_m3_per_mol == float(f"{source['molar_volume_cm3_per_mol']}e-6")

    # Pinned copies share the same IAP, reference conversion and volume term. Their
    # saturation-index difference isolates ln K and its exact temperature action.
    pinned = replace(solid, amount=Pinned(0.0))
    unit_law = ReactionLogPolynomial(0.0, 0.0, 0.0, 0.0, law.reference_temperature,
                                    law.temperature_min, law.temperature_max, law.standard_state_id)
    unit_k = replace(pinned, name=f"{case.solid}-unit-K", correlation=unit_law)
    model = liquid(case)
    for t in (case.temperature - 1, case.temperature, case.temperature + 1):
        declarations = request(case, pinned, t, case.dilute_feed)
        declarations = replace(declarations, solids=[pinned, unit_k])
        assert law.temperature_min <= t <= law.temperature_max
        result = solve(model, declarations, evidence, f"{case.solid}/law/{t}")
        actual_si, unit_si = result.solid_affinity_decades
        observables = [SolvedStateObservable(SolvedStateObservableKind.SolidSaturationIndex, i) for i in (0, 1)]
        direction = SolvedStateActionDirection(1.0, 0.0, [0.0] * len(model.component_ids), [])
        actual_slope, unit_slope = actions(model, declarations, result, observables, direction)
        values, slopes = source_terms(source, t)
        for quantity, first, second, terms in (
            ("ln-K", unit_si, actual_si, values),
            ("d-ln-K-dT", unit_slope, actual_slope, slopes),
        ):
            # Both the source expression and the native difference can cancel large terms.
            scale = LN10 * (math.fsum(map(abs, terms)) + abs(first) + abs(second))
            same(evidence, f"{case.solid}/{quantity}/{t}", LN10 * (first - second), LN10 * math.fsum(terms),
                 atol=16 * math.ulp(scale), rtol=0)

    outside = law.temperature_max + 1
    with pytest.raises(ParameterError, match="temperature outside reaction correlation") as refused:
        solve_equilibrium(model, request(case, pinned, outside, case.dilute_feed))
    evidence.observe(f"{case.solid}/outside-temperature", temperature_k=outside, message=str(refused.value))


def phase_product(case: Case, model: Mixture, result: EquilibriumResult) -> float:
    if case.solid == "calcite":
        log_activities = reaction_activities(model, result)[0].species.log_activities
        activities = [log_activities[model.component_ids.index(ion)] for ion in case.ions]
        assert all(value is not None for value in activities)
        return math.fsum(value for value in activities if value is not None)
    water, *ions = liquid_amounts(result)
    molalities = [amount / (water * MW) for amount in ions]
    reference = model.reference(case.temperature, P, solvent_fractions=(1.0, 0.0, 0.0),
                                ions=case.ions, stoichiometry=case.counts)
    mean_log_gamma = reference.activity(molalities[0] / case.counts[0]).mean_ionic_log_molality_scale
    ln_iap = math.fsum(nu * (math.log(m) + mean_log_gamma) for nu, m in zip(case.counts, molalities))
    if case.water:
        water_activity = reference.solvent_activity(x=result.mole_fractions).solvent_activity
        assert water_activity is not None
        ln_iap += case.water * math.log(water_activity)
    return ln_iap


@pytest.mark.parametrize("case", CASES, ids=[case.solid for case in CASES])
def test_evaporite_presence_and_balances(case: Case, evidence: Any) -> None:
    model = liquid(case)
    solid = solid_from_packet(case.packet, 1, case.solid)
    terms, _ = source_terms(phase_source(case), case.temperature)
    ln_k = LN10 * math.fsum(terms)
    for feed, precipitates in ((case.dilute_feed, False), (case.concentrated_feed, True)):
        label = f"{case.solid}/SLE/{feed}"
        result = solve(model, request(case, solid, case.temperature, feed), evidence, label)
        amount, = result.solid_amounts
        ln_iap = phase_product(case, model, result)
        same(evidence, f"{label}/ln-ion-product-minus-ln-K", ln_iap - ln_k,
             LN10 * result.solid_affinity_decades[0], atol=LN_IAP_LIMIT, rtol=0)
        if precipitates:
            present(evidence, label, result, 0)
            same(evidence, f"{label}/saturation", ln_iap, ln_k, atol=LN_IAP_LIMIT, rtol=0)
        else:
            assert amount == 0.0
            assert ln_iap < ln_k
        water, cation, *anions = liquid_amounts(result)
        if case.solid == "calcite":
            bicarbonate, carbonate, hydronium, hydroxide = anions
            water += (bicarbonate + 3 * hydronium + hydroxide) / 2
            anion = bicarbonate + carbonate
            same(evidence, f"{label}/charge", 2 * cation - bicarbonate - 2 * carbonate + hydronium - hydroxide, 0.0,
                 atol=ROW_LIMIT * 2 * feed, rtol=0)
        else:
            anion, = anions
        for species, fluid, count, total in zip(
            (WATER, *case.ions), (water, cation, anion), (case.water, *case.counts),
            (1 / MW, *(count * feed for count in case.counts)),
        ):
            same(evidence, f"{label}/balance/{species}", fluid + count * amount, total,
                 atol=ROW_LIMIT * total, rtol=0, solid_amount=amount, liquid_amount=fluid)


def test_halite_sylvite_packet_invariant(evidence: Any) -> None:
    """At 1 atm, replay the 8 NaCl + 4 KCl fixture beyond the Held liquid fit domain."""
    model = mixture(TERNARY)
    label = "halite-sylvite/packet-invariant"
    result = solve(model, problem(T, *INVARIANT_FEED), evidence, label)
    water, na, k, cl = liquid_amounts(result)
    halite, sylvite = result.solid_amounts
    for i, (name, cation, law) in enumerate((("halite", SODIUM, HALITE_LAW), ("sylvite", POTASSIUM, SYLVITE_LAW))):
        present(evidence, f"{label}/{name}", result, i)
        saturation(evidence, f"{label}/{name}", model, result, T, cation, law)
    for species, actual, expected in zip(TERNARY, (water, na + halite, k + sylvite, cl + halite + sylvite),
                                        (1 / MW, *INVARIANT_FEED, sum(INVARIANT_FEED))):
        same(evidence, f"{label}/balance/{species}", actual, expected, atol=ROW_LIMIT * expected, rtol=0)
    same(evidence, f"{label}/charge", na + k - cl, 0.0, atol=ROW_LIMIT * sum(INVARIANT_FEED), rtol=0)
