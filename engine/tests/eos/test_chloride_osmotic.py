"""Practical osmotic coefficients on the source's formula-unit molality basis."""
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters
from tests.equilibrium.test_neutral_coexistence import CROSS, package_rows
from tests.packets import parameters_json

COMPONENTS = ("water", "sodium-cation", "lithium-cation", "potassium-cation",
              "magnesium-cation", "calcium-cation", "chloride-anion")


@pytest.mark.release
def test_held_aqueous_chloride_osmotic_comparisons(evidence: Any) -> None:
    packet = parameters_json("held-2014-strategy2", 1)
    model = Mixture(Parameters.from_json(packet, components=COMPONENTS))
    mw = model.parameters.molar_masses[0]
    reference = model.reference(298.15, 100000., solvent_fractions=(1., 0., 0., 0., 0., 0., 0.))
    for row in package_rows(CROSS / "results", "chloride-osmotic"):
        molalities = [float(row[key]) for key in ("m_NaCl", "m_LiCl", "m_KCl", "m_MgCl2", "m_CaCl2")]
        chloride = sum(molalities[:3]) + 2. * sum(molalities[3:])
        amounts = [1. / mw, *molalities, chloride]
        x = [n / sum(amounts) for n in amounts]
        phi = reference.solvent_activity(x=x).osmotic_coefficient
        assert isinstance(phi, float) and math.isfinite(phi)
        observed = float(row["value"])
        evidence.observe(f'{row["packet"]}/{row["row"]}/phi', model=phi, reference=observed,
                         difference=phi - observed, temperature=298.15, pressure=100000., molalities=molalities)
