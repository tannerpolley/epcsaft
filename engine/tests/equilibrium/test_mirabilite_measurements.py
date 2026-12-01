"""Release comparison of mirabilite solubility with measured and PHREEQC values."""
from typing import Any

import pytest

from tests.equilibrium.pitzer import phreeqc_rows
from tests.equilibrium.test_mirabilite_thenardite import solve, sulfate_molality, thenardite_solid
from tests.native_inputs import HALITE_T as T


@pytest.mark.release
def test_mirabilite_solubility_measurement(evidence: Any) -> None:
    # Tavares et al. (1999), doi:10.1016/S0040-6031(98)00650-9, Table 2,
    # binary row observed x_ions = 0.093, counting three ions per formula unit.
    # m = x_ions / [3*(1 - x_ions)*M_water]. The design uses 1.897 mol/kg.
    measured = 1.897
    model = sulfate_molality(solve(evidence, T, 3.0))
    evidence.compare("mirabilite/Tavares/solubility-mol-kg", model, measured,
                     relative_difference=(model - measured) / measured, relative_screen=0.10,
                     source="10.1016/S0040-6031(98)00650-9, Table 2, binary observed")

    oracle = {float(row["temperature_K"]): row for row in phreeqc_rows("sodium-sulfate")}
    for temperature, phase in ((T, "mirabilite"), (313.15, "thenardite")):
        result = solve(evidence, temperature, 3.0, thenardite_solid())
        evidence.compare(f"{phase}/PHREEQC/solubility-mol-kg", sulfate_molality(result),
                         float(oracle[temperature]["Na2SO4_mol_per_kg"]), temperature_K=temperature)
    temperatures = sorted(oracle)
    first_thenardite = next(i for i, t in enumerate(temperatures) if float(oracle[t]["thenardite_SI"]) == 0)
    evidence.observe("sodium-sulfate/PHREEQC/transition", lower_K=temperatures[first_thenardite - 1],
                     upper_K=temperatures[first_thenardite])
