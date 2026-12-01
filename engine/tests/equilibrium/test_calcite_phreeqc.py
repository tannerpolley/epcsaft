"""Release comparison with the retained PHREEQC calcite rows."""
from typing import Any

import pytest

from epcsaft import Mixture
from epcsaft.equilibrium import Free, reaction_activities
from tests.equilibrium.pitzer import LN10, phreeqc_rows
from tests.equilibrium.test_calcite import (
    HYDRONIUM, SATURATED_FEED, SPECIES, calcite_parameters, calcite_problem, calcium_water_ratio, solve,
)
from tests.native_inputs import WATER_MOLAR_MASS as MW, same


@pytest.mark.release
@pytest.mark.parametrize("salt", [0, 1], ids=["dilute", "saline"])
def test_calcite_solubility_and_ph_against_phreeqc(evidence: Any, salt: int) -> None:
    model = Mixture(calcite_parameters(salt)[0])
    label = f"calcite/{salt}/saturated/PHREEQC"
    result = solve(evidence, label, model, calcite_problem(SATURATED_FEED, Free(), salt))
    assert result.solid_amounts[0] > 0.0

    water, _ = reaction_activities(model, result)
    ln_hydronium = water.species.log_activities[SPECIES.index(HYDRONIUM)]
    assert ln_hydronium is not None
    ph = -ln_hydronium / LN10  # Engine EOS single-ion convention
    calcium = calcium_water_ratio(result) / MW
    row, = [r for r in phreeqc_rows("calcite") if int(r["NaCl_feed_mol_per_kg"]) == salt]
    phreeqc_calcium = float(row["Ca_mol_per_kg"])
    phreeqc_ph = float(row["pH_MacInnes"])
    if salt == 0:
        same(evidence, f"{label}/calcium", calcium, phreeqc_calcium, atol=0.02 * phreeqc_calcium, rtol=0)
        same(evidence, f"{label}/pH", ph, phreeqc_ph, atol=0.02, rtol=0)
    else:
        evidence.compare(f"{label}/calcium", calcium, phreeqc_calcium)
        evidence.compare(f"{label}/pH", ph, phreeqc_ph)
