"""A reacting ionic liquid declared as a liquid stays on its liquid density root (#716).

Water with ions and 1-butanol with acetic acid sit in two liquids of disjoint support, with excess acid. The optimizer can
converge with the aqueous liquid on its vapor density root, which the endpoint check refuses. The driver retries once with
that liquid's packing bounded, on the direct and the ASL route."""
from __future__ import annotations

import json
import math

import pytest

from epcsaft import Mixture, Parameters, equilibrium as eq
from epcsaft.parameters import parameter_document
from tests.equilibrium.test_asl_equilibrium_record import check_equilibrium_row, fgh
from tests.packets import PACKETS, PUBLIC_ARCHIVE

pytestmark = pytest.mark.skipif(PUBLIC_ARCHIVE, reason="Held inputs are excluded from the public source archive")

PACKET = "sodium-acetate-butanol-reacting-lle/1"
SPECIES = ("water", "1-butanol", "sodium-cation", "acetate-anion", "acetic-acid", "hydrogen-cation", "hydroxide-anion")
WATER, BUTANOL, NA, ACETATE, ACID, H, OH = SPECIES
T, P, SALT = 298.15, 1.0e5, 0.001
REFUSED = [2.1, 5.0, 8.0]  # mol acetic acid; each ended on the 44 mol/m3 aqueous root before the retry


def declaration(acid: float) -> tuple[Mixture, eq.Problem]:
    mix = Mixture(Parameters.from_mapping(parameter_document(PACKETS, [(PACKET, SPECIES)])))
    records = json.loads((PACKETS / PACKET / "parameters" / "reactions.json").read_text(encoding="utf-8"))["reactions"]
    feed = {WATER: 0.8048728693464099, BUTANOL: 0.16519035302993818, NA: SALT, ACETATE: SALT, ACID: acid, H: 0.0, OH: 0.0}
    return mix, eq.Problem(
        T=T, P=P, feed=eq.Amounts(feed), row_tolerance=1e-10,
        reactions=[eq.Reaction(r["stoichiometry"], name=name,
                               reference=eq.ReactionReference(eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution),
                               correlation=eq.ReactionLogPolynomial(-r["pK"] * math.log(10), 0, 0, 0, T, T, T, f"molality-pK-{name}"))
                   for name, r in records.items()],
        neutral_reference=eq.NeutralReference(solvent=WATER, standard_molality_mol_per_kg=1.0,
                                              solute_molality_ratios={c: 1 for c in SPECIES[1:]}),
        phases=[eq.Phase("aqueous", kind="liquid", support=(WATER, NA, ACETATE, H, OH),
                         composition_guess=(0.9546402313409549, 0.022679379278461424, 0.022679379278461424,
                                            1.0101011121314253e-12, 1.0101011121314253e-06)),
                eq.Phase("organic", kind="liquid", support=(BUTANOL, ACID), composition_guess=(0.9999998565292765, 1.4347072364252828e-07))])


def asl_amounts(anchor: float, acid: float, max_steps: int) -> list[float]:
    """The 14 phase-component amounts of the ASL record anchored at `anchor` mol acid and evaluated at `acid`."""
    mix, problem = declaration(anchor)
    offset = [problem.feed.values[c] if c != ACID else 0.0 for c in SPECIES]
    options = eq.Continuation(initial_step=0.25, minimum_step=1e-3, max_steps=max_steps, max_retries_per_step=8)
    text = eq.asl_record(mix, problem, options, offset, [[float(c == ACID)] for c in SPECIES], [anchor], 0, 0.1)
    return [fgh(text, [T, P, acid], row, 0, len(SPECIES))[0] for row in range(2 * len(SPECIES))]


@pytest.mark.parametrize("acid", REFUSED)
def test_declared_aqueous_liquid_keeps_its_liquid_density_root(acid: float) -> None:
    mix, problem = declaration(acid)
    r = eq.solve_equilibrium(mix, problem)
    assert r.success and r.requested_tolerance_met, r.message
    x, y, n = list(r.phase_mole_fractions(0)), r.phase_mole_fractions(1), r.amounts
    liquid = mix.state(T, P=P, x=x, phase="liquid").molar_density
    vapor = mix.state(T, P=P, x=x, phase="vapor").molar_density
    assert liquid / vapor > 1e3  # both roots exist, so the declared kind decides
    assert math.isclose(r.molar_densities[0], liquid, rel_tol=1e-10)
    assert math.isclose(n[0] * x[2], SALT, rel_tol=1e-10)
    assert math.isclose(n[1] * y[4] + n[0] * x[3], acid + SALT, rel_tol=1e-10)
    assert abs(x[2] + x[5] - x[3] - x[6]) <= 1e-12 * (x[2] + x[5] + x[3] + x[6])


@pytest.mark.parametrize("acid", REFUSED)
def test_asl_record_retries_the_refused_liquid(acid: float) -> None:
    r = eq.solve_equilibrium(*declaration(acid))
    want = [r.amounts[p] * v for p in range(2) for v in r.phase_mole_fractions(p)]
    check_equilibrium_row(asl_amounts(acid, acid, 1), want, acid)


def test_recovered_asl_cold_solve_equals_the_continuation_value() -> None:
    """A record with a continuation budget tries its cold solve first. Main 6e8b21924 refused that solve at 5.0 mol and
    continued from the 2.0 mol anchor to the amounts below, so the recovered cold solve must return the same state."""
    aqueous = [0.8048728693463731, 0.0, 0.0009999999999999998, 0.0010927184916141117, 0.0, 9.271849165028625e-05, 3.6745510219603094e-14]
    organic = [0.0, 0.16519035302993815, 0.0, 0.0, 4.999907281508385, 0.0, 0.0]
    assert asl_amounts(2.0, 5.0, 64) == pytest.approx(aqueous + organic, rel=1e-10, abs=0.0)
