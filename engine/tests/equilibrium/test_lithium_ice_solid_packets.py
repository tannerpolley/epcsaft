"""Native verification of the Ice Ih fusion packet near normal melting (#474)."""

import json
import math
from functools import cache
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R
from epcsaft import DomainWarning, Mixture, ParameterError, Parameters, Pure, State
from epcsaft.equilibrium import (
    Amounts,
    Free,
    Molalities,
    NeutralReference,
    Phase,
    Pinned,
    Problem,
    ReactionLogPolynomial,
    ReactionReference,
    ReferenceSourceBasis,
    Solid,
    SolvedStateActionDirection,
    SolvedStateActionRequest,
    SolvedStateObservable,
    SolvedStateObservableKind,
    compile_problem,
    solid_activities,
    solve_equilibrium,
    solved_state_actions,
)
from tests.native_inputs import same
from tests.packets import parameters_json

WATER, SODIUM, CHLORIDE = SPECIES = ("water", "sodium-cation", "chloride-anion")
P0, T_MELT = 101325.0, 273.152519  # IAPWS R10-06(2009), Table 6
WATER_KG_PER_MOL = 0.01801528  # NASA CEA H2O(cr)
FUSION_J_PER_MOL = 333400.0 * WATER_KG_PER_MOL  # Harvey (2019), p. 1
ICE_M3_PER_MOL = 0.00109084388214 * WATER_KG_PER_MOL  # IAPWS Table 6
LN10 = math.log(10.0)


def ice(amount: Free | Pinned) -> Solid:
    packet = json.loads(parameters_json("iapws-2009-ice-ih", 1).read_text())
    assert (packet["schema"], packet["schema_version"]) == ("pure-solid-caloric-records", 2)
    (record,) = packet["solids"]
    assert record["solid_id"] == "ice-ih"
    assert record["formula"] == {WATER: 1}
    source = record["dissolution"]
    assert source["form"] == "reaction_constant_ln_polynomial"
    assert source["source_basis"] == "pure-liquid-mole-fraction"
    lower, upper = source["valid_K"]
    pressure_min, pressure_max = source["valid_Pa"]
    law = ReactionLogPolynomial(
        **source["coefficients"], reference_temperature=source["T_ref_K"], temperature_min=lower,
        temperature_max=upper, standard_state_id=source["source_basis"],
    )
    return Solid(
        record["solid_id"], formula=record["formula"], correlation=law, amount=amount,
        reference=ReactionReference(ReferenceSourceBasis.RawMoleFractionInfiniteDilution, source["reference_pressure_Pa"]),
        molar_volume_m3_per_mol=record["molar_volume_m3_per_mol"],
        pressure_min_pa=pressure_min, pressure_max_pa=pressure_max,
    )


@cache
def pure_water() -> Pure:
    return Pure(Parameters.from_json(parameters_json("feos-gross-sadowski-2002", 1), components=[WATER]))


def pure_request(temperature: float, pressure: float = P0, amount: Free | Pinned = Pinned(0.0)) -> Problem:
    return Problem(
        T=temperature, P=pressure, phases=[Phase("L", kind="liquid")], feed=Amounts({WATER: 1.0}),
        solids=[ice(amount)], neutral_reference=NeutralReference(
            solvent=WATER, solute_molality_ratios={}, standard_molality_mol_per_kg=1.0,
        ),
    )


@pytest.mark.parametrize("temperature", [272.15, 272.65, 273.15, T_MELT, 273.16])
def test_ice_source_fusion_law(evidence: Any, temperature: float) -> None:
    model, request = pure_water(), pure_request(temperature)
    result = solve_equilibrium(model, request)
    assert result.success, result.message

    # At P0 pure liquid water has unit activity at every T. Both SI and its
    # exact thermal action therefore isolate the corresponding source-law term.
    observable = SolvedStateObservable(SolvedStateObservableKind.SolidSaturationIndex)
    direction = SolvedStateActionDirection(1.0, 0.0, [0.0], [])
    batch = solved_state_actions(
        compile_problem(model, request), result, SolvedStateActionRequest([observable], [direction]),
    )
    (entry,) = batch.results
    assert entry.action is not None, entry.status
    ln_k = -LN10 * result.solid_affinity_decades[0]
    expected = FUSION_J_PER_MOL / R * (1.0 / T_MELT - 1.0 / temperature)
    same(evidence, f"ice-ih/ln-K/{temperature}", ln_k, expected, atol=1e-10, rtol=0.0)
    same(evidence, f"ice-ih/dln-K-dT/{temperature}", -LN10 * entry.action,
         FUSION_J_PER_MOL / (R * temperature**2), atol=1e-11, rtol=0.0)
    if temperature == T_MELT:
        same(evidence, "ice-ih/melting/mu-liquid-minus-solid", -ln_k * R * temperature, 0.0,
             atol=R * temperature * 1e-10, rtol=0.0)
    elif temperature < T_MELT:
        assert ln_k < 0.0
    else:
        assert ln_k > 0.0
        liquid_only = solve_equilibrium(model, pure_request(temperature, amount=Free()))
        assert liquid_only.success, liquid_only.message
        assert liquid_only.solid_amounts == [0.0]
        assert liquid_only.solid_affinity_decades[0] < 0.0


@pytest.mark.parametrize("temperature", [272.14, 273.17])
def test_ice_refuses_temperature_outside_fusion_law(temperature: float) -> None:
    with pytest.raises(ParameterError, match="temperature outside reaction correlation"):
        solve_equilibrium(pure_water(), pure_request(temperature))


def log_phi_water(state: State) -> float:
    coefficients = state.log_fugacity_coefficient
    assert coefficients is not None and coefficients[0] is not None
    return coefficients[0]


@pytest.mark.parametrize("pressure", [100000.0, 101325.0])
def test_ice_pressure_reference(evidence: Any, pressure: float) -> None:
    model = pure_water()
    result = solve_equilibrium(model, pure_request(T_MELT, pressure))
    assert result.success, result.message
    ln_fugacity_ratio = (
        log_phi_water(model.state(T_MELT, P=pressure, phase="liquid"))
        - log_phi_water(model.state(T_MELT, P=P0, phase="liquid")) + math.log(pressure / P0)
    )
    pressure_term = ICE_M3_PER_MOL * (pressure - P0) / (R * T_MELT)
    same(evidence, f"ice-ih/pressure-affinity/{pressure}", LN10 * result.solid_affinity_decades[0],
         ln_fugacity_ratio - pressure_term, atol=1e-10, rtol=0.0)
    if pressure < P0:
        assert result.solid_affinity_decades[0] > 0.0


@pytest.mark.parametrize("pressure", [99999.0, 101326.0, 200000.0])
def test_ice_refuses_pressure_outside_fusion_law(pressure: float) -> None:
    with pytest.raises(ParameterError, match="solid ice-ih: pressure outside reaction correlation"):
        solve_equilibrium(pure_water(), pure_request(T_MELT, pressure))


@pytest.mark.parametrize(
    ("lower", "upper", "message"),
    [
        (0.0, None, "pressure bounds must be positive and finite"),
        (None, math.inf, "pressure bounds must be positive and finite"),
        (P0, 100000.0, "pressure_min_pa must not exceed pressure_max_pa"),
    ],
)
def test_ice_refuses_invalid_pressure_bounds(lower: float | None, upper: float | None, message: str) -> None:
    request = pure_request(T_MELT)
    request.solids[0].pressure_min_pa = lower
    request.solids[0].pressure_max_pa = upper
    with pytest.raises(ParameterError, match=message):
        compile_problem(pure_water(), request)


@pytest.mark.parametrize(("molality", "freezes"), [(0.0003, True), (0.002, False)])
def test_ice_in_dilute_brine(evidence: Any, molality: float, freezes: bool) -> None:
    model = Mixture(Parameters.from_json(parameters_json("held-2014-nacl-temperature-refit", 1),
                                         components=list(SPECIES)))
    request = Problem(
        T=273.15, P=100000.0, phases=[Phase("L", kind="liquid")], solids=[ice(Free())],
        feed=Molalities({SODIUM: molality, CHLORIDE: molality}, solvent=(WATER,), solvent_mass_kg=1.0),
        neutral_reference=NeutralReference(
            solvent=WATER, solute_molality_ratios={SODIUM: 1.0, CHLORIDE: 1.0}, standard_molality_mol_per_kg=1.0,
        ),
    )
    # The packet also carries a 298.15 K domain for its inherited chloride records.
    with pytest.warns(DomainWarning, match="held-2014-chlorides-298-15-k-1-bar"):
        result = solve_equilibrium(model, request)
    assert result.success, result.message
    (solid_mol,) = result.solid_amounts
    (si,) = result.solid_affinity_decades
    liquid = [result.amounts[0] * x for x in result.phase_mole_fractions(0)]
    label = f"ice-ih/brine/{molality}"
    evidence.observe(label, solid_mol=solid_mol, liquid_mol=liquid, SI=si)
    if freezes:
        assert solid_mol > 0.0 and liquid[0] > 0.0
        assert solid_activities(result) == [1.0]
        same(evidence, f"{label}/saturation", si * LN10, 0.0, atol=1e-9, rtol=0.0)
    else:
        assert solid_mol == 0.0
        assert si < 0.0
    feed = (1.0 / WATER_KG_PER_MOL, molality, molality)
    inventory = (liquid[0] + solid_mol, liquid[1], liquid[2])
    for species, actual, initial in zip(SPECIES, inventory, feed, strict=True):
        same(evidence, f"{label}/balance/{species}", actual, initial, atol=initial * 1e-10, rtol=0.0)
