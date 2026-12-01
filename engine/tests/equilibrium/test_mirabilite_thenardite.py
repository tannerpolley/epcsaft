"""Na₂SO₄–H₂O with the Held–Cameretti–Sadowski 2008 packet, version 4."""

from dataclasses import replace
from functools import cache
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters
from epcsaft.equilibrium import (
    EquilibriumResult, Molalities, NeutralReference, Phase, Pinned, Problem, Solid, solid_activities, solve_equilibrium,
)
from tests.equilibrium.pitzer import LN10, REFERENCE, dissolution_law, ln_k
from tests.native_inputs import HALITE_P as P, HALITE_T as T, WATER_MOLAR_MASS as MW, same
from tests.packets import parameters_json

WATER, SODIUM, SULFATE = SPECIES = ("water", "sodium-cation", "sulfate-anion")
# pitzer.dat PHASES, Mirabilite and Thenardite. Appelo (2015) Table 2 gives
# the same coefficients. Table 3, A4, covers 273.15–493.15 K for the system.
# The declarations here are limited to the 293.15–313.15 K sweep.
MIRABILITE_COEFFICIENTS = (-301.9326, -0.16232, 0.0, 141.078, 0.0, 0.0)
THENARDITE_COEFFICIENTS = (57.185, 0.086024, 0.0, -30.8341, 0.0, -7.6905e-5)
TEMPERATURES = (293.15, 298.15, 303.15, 308.15, 313.15)


@cache
def mixture() -> Mixture:
    return Mixture(Parameters.from_json(parameters_json("held-cameretti-sadowski-2008", 4), components=SPECIES))


def sulfate_problem(temperature: float, feed: float, thenardite: Solid | None = None) -> Problem:
    mirabilite = Solid(
        "mirabilite", formula={WATER: 10.0, SODIUM: 2.0, SULFATE: 1.0}, reference=REFERENCE,
        correlation=dissolution_law(MIRABILITE_COEFFICIENTS, (TEMPERATURES[0], TEMPERATURES[-1])),
        molar_volume_m3_per_mol=216e-6,
    )
    return Problem(
        T=temperature, P=P, phases=[Phase("L", kind="liquid")],
        solids=[mirabilite] if thenardite is None else [mirabilite, thenardite],
        feed=Molalities({SODIUM: 2 * feed, SULFATE: feed}, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=NeutralReference(solvent=WATER, solute_molality_ratios={SODIUM: 2, SULFATE: 1},
                                           standard_molality_mol_per_kg=1.0),
    )


def thenardite_solid() -> Solid:
    return Solid(
        "thenardite", formula={SODIUM: 2.0, SULFATE: 1.0}, reference=REFERENCE,
        correlation=dissolution_law(THENARDITE_COEFFICIENTS, (TEMPERATURES[0], TEMPERATURES[-1])),
        molar_volume_m3_per_mol=52.9e-6,
    )


def sulfate_molality(result: EquilibriumResult) -> float:
    x_water, _, x_sulfate = result.mole_fractions
    return x_sulfate / (MW * x_water)


def solve(evidence: Any, temperature: float, feed: float, thenardite: Solid | None = None) -> EquilibriumResult:
    result = solve_equilibrium(mixture(), sulfate_problem(temperature, feed, thenardite))
    label = f"sodium-sulfate/{temperature}/{feed}"
    evidence.observe(
        label, temperature_K=temperature, feed_molality=feed, message=result.message,
        mole_fractions=result.mole_fractions, phase_amounts_mol=result.amounts,
        solid_amounts_mol=result.solid_amounts, saturation_indices=result.solid_affinity_decades,
    )
    assert result.success, result.message
    same(evidence, f"{label}/classified-residual", max(map(abs, result.classified_residuals)), 0.0, atol=1e-10, rtol=0)
    return result


def log_water_activity(result: EquilibriumResult, temperature: float) -> float:
    pure = (1.0, 0.0, 0.0)
    x = result.mole_fractions
    liquid = mixture().state(temperature, P=P, x=x, phase="liquid").log_fugacity_coefficient
    reference = mixture().state(temperature, P=P, x=pure, phase="liquid").log_fugacity_coefficient
    assert liquid is not None and liquid[0] is not None
    assert reference is not None and reference[0] is not None
    return math.log(x[0]) + liquid[0] - reference[0]


def mirabilite_saturation_and_balances(evidence: Any, feed: float) -> float:
    result = solve(evidence, T, feed)
    assert result.solid_amounts[0] > 0.0
    assert solid_activities(result) == [1.0]
    label = f"mirabilite/{feed}"
    same(evidence, f"{label}/saturation-index", result.solid_affinity_decades[0], 0.0, atol=1e-10, rtol=0)
    m = sulfate_molality(result)
    reference = mixture().reference(T, P, solvent_fractions=(1.0, 0.0, 0.0),
                                    ions=(SODIUM, SULFATE), stoichiometry=(2, 1))
    gamma = reference.activity(m).mean_ionic_molality_scale
    ln_aw = log_water_activity(result, T)
    same(evidence, f"{label}/ln-ion-product", math.log(4 * (m * gamma)**3) + 10 * ln_aw,
         ln_k(MIRABILITE_COEFFICIENTS, T), atol=1e-9, rtol=0, sulfate_molality=m, ln_water_activity=ln_aw)

    for name, x, stoich, total in zip(SPECIES, result.mole_fractions, (10, 2, 1), (1 / MW, 2 * feed, feed)):
        amount = result.amounts[0] * x + stoich * result.solid_amounts[0]
        same(evidence, f"{label}/balance/{name}", amount, total, atol=1e-10 * total, rtol=0)
    return m


def test_mirabilite_saturation_and_balances(evidence: Any) -> None:
    mirabilite_saturation_and_balances(evidence, 3.0)


@pytest.mark.release
def test_mirabilite_feed_invariant_molality(evidence: Any) -> None:
    at_three = sulfate_molality(solve(evidence, T, 3.0))
    at_four = mirabilite_saturation_and_balances(evidence, 4.0)
    same(evidence, "mirabilite/feed-invariant-molality", at_four, at_three, atol=0, rtol=1e-8)


@pytest.mark.release
def test_pinned_thenardite_saturation_index(evidence: Any) -> None:
    result = solve(evidence, T, 3.0, replace(thenardite_solid(), amount=Pinned(0.0)))
    assert result.solid_amounts[0] > 0.0 and result.solid_amounts[1] == 0.0
    thenardite_index = result.solid_affinity_decades[1]
    assert thenardite_index < 0.0
    expected = ln_k(MIRABILITE_COEFFICIENTS, T) - ln_k(THENARDITE_COEFFICIENTS, T) - 10 * log_water_activity(result, T)
    same(evidence, "thenardite/pinned/ln-ion-product-over-K", thenardite_index * LN10, expected, atol=1e-9, rtol=0)


@pytest.mark.release
def test_mirabilite_thenardite_transition(evidence: Any) -> None:
    present = []
    for temperature in TEMPERATURES:
        result = solve(evidence, temperature, 3.0, thenardite_solid())
        (index,) = [i for i, n in enumerate(result.solid_amounts) if n > 0.0]
        present.append(index)
        assert result.solid_amounts[1 - index] == 0.0
        assert result.solid_affinity_decades[1 - index] < 0.0
        same(evidence, f"sodium-sulfate/{temperature}/present-saturation-index",
             result.solid_affinity_decades[index], 0.0, atol=1e-10, rtol=0, sulfate_molality=sulfate_molality(result))

    assert present[0] == 0 and present[-1] == 1 and present == sorted(present)
    first_thenardite = present.index(1)
    # The 305.53 K invariant is reported in doi:10.1016/j.jct.2017.03.028, section 2.
    evidence.observe("sodium-sulfate/transition", lower_K=TEMPERATURES[first_thenardite - 1],
                     upper_K=TEMPERATURES[first_thenardite], measured_K=305.53)
