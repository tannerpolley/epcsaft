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


def test_chloride_strength_and_finite_calorics_across_support_change() -> None:
    from epcsaft import IdealPolynomial, ParameterError, PropertyActionStatus
    from tests.native_inputs import record

    ids = ("water", "sodium-cation", "calcium-cation", "chloride-anion")
    parameters = Parameters.from_json(parameters_json("held-2014-strategy2", 2), components=ids)
    form = IdealPolynomial([30., 0.], 300., 1000., 50.)
    thermal = record(form, form, form, form)
    # Only Ca and Cl need ideal records. NaCl is already in the initial inventory.
    thermal.component_intervals = [[], [], thermal.component_intervals[2], thermal.component_intervals[3]]
    model = Mixture(parameters, thermochemistry=thermal)
    ref = model.reference(
        298.15, 1e5, solvent_fractions=(1., 0., 0., 0.), ions=(ids[3], ids[2]), stoichiometry=(2, 1),
    )
    activity = ref.activity(0.5, solute_molalities=(0., 1., 0.5, 2.))
    assert activity.ionic_strength_mol_per_kg == pytest.approx(2.5, rel=1e-10)
    assert activity.solute_molalities == pytest.approx([0., 1., 0.5, 2.], rel=1e-10)
    assert activity.ionic_strength_mol_per_m3 > activity.solute_molarities[3]
    result = ref.apparent_properties(background_moles=(45., 1., 0., 1.), increment_mol=1., final_increment_mol=0.25)
    assert result.solution.state is not None
    endpoint = model.state(298.15, P=1e5, x=(0.9, 0.02, 0.02, 0.06), phase="liquid")
    assert result.solution.state.molar_density == pytest.approx(endpoint.molar_density, rel=1e-10)
    assert result.enthalpy_limit.status == result.relative_enthalpy.status == PropertyActionStatus.SupportChange
    assert result.dilution_enthalpy is not None
    for quantity in (result.volume, result.enthalpy, result.isobaric_heat_capacity, result.dilution_enthalpy):
        assert quantity.status == PropertyActionStatus.Available and quantity.value is not None
        assert math.isfinite(quantity.value)
    with pytest.raises(ParameterError, match="electroneutral"):
        ref.apparent_properties(background_moles=(48., 1., 0., 0.), increment_mol=0.5)
    with pytest.raises(ParameterError, match="positive"):
        ref.apparent_properties(background_moles=(48., 1., 0., 1.), increment_mol=0.)
