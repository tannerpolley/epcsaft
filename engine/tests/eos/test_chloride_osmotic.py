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


def test_osmotic_pressure_uses_the_named_liquid_and_solution_pressure() -> None:
    from epcsaft import DensityBranch, OsmoticPressureStatus, ParameterError
    from tests.native_inputs import associating_binary

    model = Mixture(associating_binary())
    # The first component is the non-water solvent, distinct from the stored pure reference.
    ref = model.reference(298.15, 5e7, solvent_fractions=(0., 1.))
    pure = ref.osmotic_pressure(x=(1., 0.), solvent="s0")
    assert pure.status == OsmoticPressureStatus.Available
    assert pure.value == pure.osmotic_pressure_constant_volume == 0.
    result = ref.osmotic_pressure(x=(0.95, 0.05), solvent="s0")
    assert result.status == OsmoticPressureStatus.Available, result.cause
    assert result.value is not None and 0 < result.value < ref.P
    assert result.lower and result.upper and result.candidate and result.solution
    assert result.lower.residual_j_per_mol <= 0 <= result.upper.residual_j_per_mol
    assert result.candidate.pure.requested_density_branch == DensityBranch.Liquid
    assert result.solution.requested_pressure == ref.P
    assert result.candidate.pure.requested_pressure == pytest.approx(ref.P - result.value, rel=1e-10)
    with pytest.raises(ParameterError, match="positive mole fraction"):
        ref.osmotic_pressure(x=(0., 1.), solvent="s0")


@pytest.mark.parametrize("temperature, pressure, x, expected_pi", [
    pytest.param(300., 5e6, (0.04224, 0.95776), None, id="near-liquid-limit"),
    pytest.param(298.15, 5e7, (1e-7, 0.9999999), None, id="within-density-allowance"),
    # Independent pure-liquid closures at 7.4 and 3.916125787914 MPa (#469).
    pytest.param(300., 5e7, (0.6898677153473081, 0.3101322846526919), 42_600_000., id="late-bracket"),
    pytest.param(300., 5e7, (0.727021304523265, 0.2729786954767351), 46_083_874.212, id="long-traversal"),
])
def test_osmotic_crossing_on_connected_liquid(
    temperature: float, pressure: float, x: tuple[float, float], expected_pi: float | None,
) -> None:
    from epcsaft import OsmoticPressureStatus, tolerances
    from tests.native_inputs import ETHANE, parameters

    model = Mixture(parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.)]))
    ref = model.reference(temperature, pressure, solvent_fractions=(0., 1.))
    result = ref.osmotic_pressure(x=x, solvent="s1")
    assert result.status == OsmoticPressureStatus.Available, result.cause
    assert result.value is not None and 0 < result.value < pressure
    if expected_pi is not None:
        assert result.value == pytest.approx(expected_pi, rel=1e-10, abs=0)
    assert result.lower and result.upper and result.candidate
    assert result.lower.residual_j_per_mol <= 0 <= result.upper.residual_j_per_mol
    assert abs(result.candidate.residual_j_per_mol) <= result.chemical_tolerance_j_per_mol
    assert result.candidate.projected_error_pa <= result.candidate.pressure_tolerance_pa

    # Cold liquid closures independently check the returned pressure via solvent fugacity.
    pure = model.state(temperature, P=pressure - result.value, x=ref.solvent_fractions, phase="liquid")
    solution = model.state(temperature, P=pressure, x=x, phase="liquid")
    for state in (pure, solution):
        assert state.density_pressure_closure and state.density_pressure_closure.requested_tolerance_met
        assert not state.density_branch_mismatch and state.pressure_density_derivative > 0
    assert pure.fugacity and solution.fugacity
    assert pure.fugacity[1] is not None and 0 < pure.fugacity[1] < math.inf
    assert solution.fugacity[1] is not None and 0 < solution.fugacity[1] < math.inf
    # The reduced pressure tolerance bounds the log fugacity residual for both liquids here.
    reduced = next(row.value for row in tolerances() if row.name == "DENSITY_ROOT_RESIDUAL")
    assert pure.fugacity[1] == pytest.approx(solution.fugacity[1], rel=reduced, abs=0)


def test_osmotic_pressure_no_crossing_keeps_the_finite_interval() -> None:
    from epcsaft import OsmoticPressureStatus
    from tests.native_inputs import ETHANE, parameters

    # Identical ethane components give a solvent activity of exactly one half.
    model = Mixture(parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.)]))
    ref = model.reference(200., 1e5, solvent_fractions=(0., 1.))
    result = ref.osmotic_pressure(x=(0.5, 0.5), solvent="s1")
    assert result.status == OsmoticPressureStatus.NoCrossing, result.cause
    assert result.value is None and result.lower and result.upper and result.candidate
    assert result.lower.pure.requested_pressure == 1. and result.upper.pure.requested_pressure == ref.P
    assert 0 < result.lower.residual_j_per_mol < result.upper.residual_j_per_mol
    assert result.candidate.projected_error_pa > result.candidate.pressure_tolerance_pa


def test_chloride_pressure_requires_a_closed_lower_endpoint(evidence: Any) -> None:
    from epcsaft import OsmoticPressureStatus, ParameterError

    ids = ("water", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(parameters_json("held-2014-strategy2", 2), components=ids))
    ref = model.reference(298.15, 1e5, solvent_fractions=(1., 0., 0.))
    x = (0.9, 0.05, 0.05)
    result = ref.osmotic_pressure(x=x, solvent="water")
    assert result.value is None and result.candidate and result.candidate.residual_j_per_mol > 0
    # The 1 Pa pressure tolerance can fall between adjacent representable liquid densities.
    pure = model.state(ref.T, P=1., x=ref.solvent_fractions, phase="liquid", anchor=result.pure_at_solution_pressure)
    closure = pure.density_pressure_closure
    assert closure
    if closure.requested_tolerance_met:
        assert result.status == OsmoticPressureStatus.NoCrossing
        assert result.lower and result.lower.pure.requested_pressure == 1.
    else:
        assert result.status == OsmoticPressureStatus.Unresolved
        assert result.trial_closure and result.trial_pressure_pa == 1.
        assert result.trial_closure.signed_residual_pa == closure.signed_residual_pa
        assert result.candidate.pure.requested_pressure == ref.P
    evidence.observe("chloride-lower-pressure", model=closure.achieved_pressure_pa, reference=1.,
                     residual_pa=closure.signed_residual_pa, relative_tolerance=closure.relative_tolerance,
                     estimate=result.osmotic_pressure_constant_volume, status=str(result.status))
    estimate = ref.osmotic_pressure_constant_volume(x=x, solvent="water")
    assert estimate is not None and math.isfinite(estimate) and estimate > ref.P
    assert estimate == result.osmotic_pressure_constant_volume
    with pytest.raises(ParameterError, match="neutral solvent"):
        ref.osmotic_pressure(x=x, solvent=ids[1])


def test_negative_osmotic_pressure_follows_the_pure_branch_upward() -> None:
    from epcsaft import OsmoticPressureStatus
    from tests.native_inputs import ETHANE, parameters

    # A repulsive unlike interaction raises the second component's activity above unity.
    model = Mixture(parameters(((16.043, 1., 3.7039, 150.03), ETHANE), [("k_ij", (0, 1), 0.5)]))
    ref = model.reference(150., 5e6, solvent_fractions=(0., 1.))
    x = (0.5, 0.5)
    activity = ref.solvent_activity(x=x).solvent_activity
    assert activity is not None and activity > 1
    result = ref.osmotic_pressure(x=x, solvent="s1")
    assert result.status == OsmoticPressureStatus.Available, result.cause
    assert result.value is not None and result.value < 0
    assert result.osmotic_pressure_constant_volume is not None and result.osmotic_pressure_constant_volume < 0
    assert result.lower and result.upper and result.candidate
    assert result.candidate.pure.requested_pressure is not None and ref.P < result.candidate.pure.requested_pressure
    assert result.lower.residual_j_per_mol <= 0 <= result.upper.residual_j_per_mol


def test_vapor_only_reference_cannot_supply_either_osmotic_pressure() -> None:
    from epcsaft import OsmoticPressureStatus
    from tests.native_inputs import aqueous_electrolyte

    ref = Mixture(aqueous_electrolyte()).reference(650., 100., solvent_fractions=(1., 0., 0.))
    result = ref.osmotic_pressure(x=(1., 0., 0.), solvent="s0")
    assert result.status == OsmoticPressureStatus.PressureLimit, result.cause
    assert result.pure_at_solution_pressure and result.pure_at_solution_pressure.density_branch_mismatch
    assert result.value is None and result.osmotic_pressure_constant_volume is None


def test_osmotic_pressure_requires_chemical_closure_even_when_pressure_closes() -> None:
    from epcsaft import OsmoticPressureStatus
    from tests.native_inputs import aqueous_electrolyte

    # Demand a reduced row below binary64 resolution while retaining the ordinary density control.
    model = Mixture(aqueous_electrolyte(), solver_options={"EQUILIBRIUM_ROW_RESIDUAL": math.ulp(1.)**2})
    ref = model.reference(298.15, 5e7, solvent_fractions=(1., 0., 0.))
    result = ref.osmotic_pressure(x=(0.9, 0.05, 0.05), solvent="s0")
    assert result.status == OsmoticPressureStatus.Unresolved and result.value is None
    assert result.candidate and result.lower and result.upper
    assert result.lower.residual_j_per_mol < 0 < result.upper.residual_j_per_mol
    assert abs(result.candidate.residual_j_per_mol) > result.chemical_tolerance_j_per_mol
    assert result.candidate.projected_error_pa <= result.candidate.pressure_tolerance_pa
    assert result.osmotic_pressure_constant_volume is not None
