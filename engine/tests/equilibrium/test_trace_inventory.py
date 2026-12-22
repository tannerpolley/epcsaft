"""Retained softened-water feed from #639, with all solids fixed at zero."""

import math
from typing import Any

from epcsaft import Mixture, Parameters
from epcsaft import equilibrium as eq
from tests.equilibrium.pitzer import REFERENCE
from tests.equilibrium.test_calcite import LN_K_WATER
from tests.packets import parameters_json

FEED = {
    "water": 51.097897013980884,
    "sodium-cation": 5.0983985645729915,
    "potassium-cation": 0.09990278192625576,
    "lithium-cation": 0.056738956809674605,
    "magnesium-cation": 1.363811407212802e-06,
    "calcium-cation": 5.589626891971986e-07,
    "strontium-cation": 1.1089338548814893e-07,
    "barium-cation": 2.535964565915622e-06,
    "chloride-anion": 5.190898465620766,
    "bromide-anion": 0.062101975497109295,
    "sulfate-anion": 0.0010245007275710729,
    "hydronium-cation": 0.0,
    "hydroxide-anion": 0.0,
}
ORDERS = (
    (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
    (12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0),
    (4, 5, 6, 7, 0, 1, 2, 3, 8, 9, 10, 11, 12),
    (0, 1, 2, 3, 8, 9, 10, 11, 12, 4, 5, 6, 7),
    (6, 0, 8, 4, 11, 2, 7, 10, 1, 12, 5, 9, 3),
)


def test_trace_inventory_and_equilibrium(evidence: Any) -> None:
    packet = parameters_json("held-cameretti-sadowski-2008", 4)
    total = math.fsum(FEED.values())
    # The dilution path requires exact neutrality. Twelve positive charge units
    # balance eight chlorides, one bromide, one sulfate and one hydroxide.
    ratios = {name: 1.0 for name in FEED if name != "water"}
    ratios["chloride-anion"] = 8.0
    reference = eq.NeutralReference(solvent="water", solute_molality_ratios=ratios,
                                    standard_molality_mol_per_kg=1.0)
    reaction_species = {"water": -2.0, "hydronium-cation": 1.0, "hydroxide-anion": 1.0}
    reaction = eq.Reaction(reaction_species,
                           equilibrium_constant=math.exp(LN_K_WATER), reference=REFERENCE)
    problem = eq.Problem(T=298.15, P=100000.0, feed=eq.Amounts(FEED), phases=[eq.Phase("L", kind="liquid")],
                         reactions=[reaction], neutral_reference=reference)
    baseline: dict[str, tuple[float, float]] = {}
    for case, order in enumerate(ORDERS):
        species = [tuple(FEED)[i] for i in order]
        model = Mixture(Parameters.from_json(packet, components=species))
        compiled = eq.compile_problem(model, problem)
        assert not compiled.removed_species
        for fraction in (False, True):
            bounds = eq.inventory_bounds(compiled, list(range(len(species))), fraction, 0.0)
            for name, bound in zip(species, bounds, strict=True):
                evidence.observe(f"trace/{case}/{fraction}/{name}", maximum=bound.maximum,
                                 balance=bound.balance_residual, normalization=bound.normalization_residual,
                                 lower_bound=bound.lower_bound_residual)
                assert bound.status == "optimal" and bound.maximum is not None
                maximum = FEED[name] or FEED["water"] / 2
                assert math.isclose(bound.maximum, maximum / (total if fraction else 1), rel_tol=1e-12)
                assert max(bound.balance_residual, bound.normalization_residual, bound.lower_bound_residual) <= 1e-10
        result = eq.solve_equilibrium(model, problem)
        residual = max(map(abs, result.classified_residuals), default=math.inf)
        evidence.observe(f"trace/{case}", species=species, status=result.message, iterations=result.iterations,
                         residual=residual, mole_fractions=result.mole_fractions, amounts=result.amounts)
        assert result.success, result.message
        assert residual <= 1e-10
        for name, x in zip(species, result.mole_fractions, strict=True):
            amount = result.amounts[0] * x
            assert x > 0.0
            if name not in reaction_species:
                assert math.isclose(amount, FEED[name], rel_tol=1e-10)
            if case == 0:
                baseline[name] = x, amount
            else:
                x0, n0 = baseline[name]
                # Compare on the balance basis, including products formed from zero feed.
                assert abs(x - x0) <= 1e-12
                assert abs(amount - n0) <= 1e-12
