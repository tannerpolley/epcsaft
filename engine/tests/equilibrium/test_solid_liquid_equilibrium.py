"""Biphenyl solubility in toluene from the Schröder–van Laar law (#377)."""

import csv
import math
from pathlib import Path
from typing import Any

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, Parameters, Pure, State
from epcsaft.equilibrium import (
    Amounts, EquilibriumResult, Free, NeutralReference, Phase, Pinned, Problem, ReactionLogPolynomial,
    ReactionReference, ReferenceSourceBasis, Solid, SpeciesReference, solid_activities, solve_equilibrium,
)
from tests.native_inputs import same
from tests.packets import PACKETS

SPECIES = ("biphenyl", "toluene")
PACKET = "gross-sadowski-2001/3"
T, P0 = 298.15, 101325.0  # K, Pa
# Chirico et al. (1989), NIST WebBook biphenyl enthalpy-of-fusion row.
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C92524&Mask=4#Thermo-Phase
T_M, DH_FUS = 342.098, 18576.0  # K, J/mol
# Test input. V_s(P - P0)/(RT) is zero at P0 and about 0.519 at 10 MPa.
V_SOLID = 1.3e-4  # m³/mol
FUSION = ReactionLogPolynomial(DH_FUS / (R * T_M), -DH_FUS / R, 0.0, 0.0, T_M, 250.0, T_M,
                               "pure-liquid-mole-fraction")
CLAPEYRON_ROWS = Path(__file__).resolve().parents[1] / "cases/solid-liquid-equilibrium/results/clapeyron-solubility-rows.csv"


def biphenyl_log_fugacity_coefficient(state: State) -> float:
    coefficients = state.log_fugacity_coefficient
    assert coefficients is not None and coefficients[0] is not None
    return coefficients[0]


def test_biphenyl_solubility(evidence: Any) -> None:
    mixture = Mixture(Parameters.from_packets(PACKETS, [(PACKET, SPECIES)], k_ij={SPECIES: 0.0}))
    pure = Pure(Parameters.from_packets(PACKETS, [(PACKET, SPECIES[:1])]))

    def solve(pressure: float, biphenyl: float, toluene: float, amount: Free | Pinned = Free()) -> EquilibriumResult:
        problem = Problem(
            T=T, P=pressure, phases=[Phase("L", kind="liquid")],
            feed=Amounts({"biphenyl": biphenyl, "toluene": toluene}),
            solids=[Solid("biphenyl(s)", formula={"biphenyl": 1.0}, correlation=FUSION, amount=amount,
                          reference=ReactionReference(ReferenceSourceBasis.RawMoleFractionInfiniteDilution, P0),
                          molar_volume_m3_per_mol=V_SOLID)],
            neutral_reference=NeutralReference(
                solvent="toluene", standard_molality_mol_per_kg=1.0, solute_molality_ratios={"biphenyl": 1.0},
                species_reference={"biphenyl": SpeciesReference.PureLiquid}),
        )
        result = solve_equilibrium(mixture, problem)
        evidence.observe("biphenyl/SLE", pressure_Pa=pressure, T_K=T, feed=[biphenyl, toluene],
                         pinned=isinstance(amount, Pinned), success=result.success, message=result.message,
                         x=result.mole_fractions, liquid_mol=result.amounts, solid_mol=result.solid_amounts,
                         SI=result.solid_affinity_decades, classified_residuals=result.classified_residuals)
        return result

    saturated = solve(P0, 1.0, 1.0)
    excess = solve(P0, 1.5, 1.0)
    dilute = solve(P0, 0.25, 1.0)
    pinned = solve(P0, 0.25, 1.0, Pinned(0.0))
    compressed = solve(1e7, 1.0, 1.0)
    for result in (saturated, excess, dilute, pinned, compressed):
        assert result.success, result.message

    pure_ln_phi = biphenyl_log_fugacity_coefficient(pure.state(T, P=P0, phase="liquid"))
    ln_k = -DH_FUS / R * (1.0 / T - 1.0 / T_M)
    evidence.observe("biphenyl/fusion-law", ln_k=ln_k, ideal_x=math.exp(ln_k))

    def log_fugacity_residual(result: EquilibriumResult) -> float:
        x = result.phase_mole_fractions(0)
        pressure = result.pressure
        assert pressure is not None
        ln_phi = biphenyl_log_fugacity_coefficient(mixture.state(T, P=pressure, x=x, phase="liquid"))
        return (math.log(x[0]) + ln_phi - pure_ln_phi + math.log(pressure / P0)
                - ln_k - V_SOLID * (pressure - P0) / (R * T))

    for pressure, result in ((P0, saturated), (1e7, compressed)):
        assert result.pressure == pressure
        same(evidence, f"biphenyl/ln-fugacity/{pressure:g}", log_fugacity_residual(result), 0.0,
             atol=1e-9, rtol=0.0)
        assert solid_activities(result) == [1.0]
    assert dilute.solid_amounts == pinned.solid_amounts == [0.0]
    assert dilute.solid_affinity_decades[0] < 0.0
    same(evidence, "biphenyl/pinned-SI", pinned.solid_affinity_decades[0], log_fugacity_residual(pinned) / math.log(10.0),
         atol=1e-9, rtol=0.0)

    x_sat = saturated.phase_mole_fractions(0)[0]
    same(evidence, "biphenyl/feed-invariant-solubility", excess.phase_mole_fractions(0)[0], x_sat, atol=0.0, rtol=1e-8)
    for feed, result in ((1.0, saturated), (1.5, excess)):
        assert result.solid_amounts[0] > 0.0
        x_biphenyl, x_toluene = result.phase_mole_fractions(0)
        liquid = result.amounts[0]
        same(evidence, f"biphenyl/balance/{feed}", result.solid_amounts[0] + liquid * x_biphenyl, feed,
             atol=1e-10 * feed, rtol=0.0)
        same(evidence, f"toluene/balance/{feed}", liquid * x_toluene, 1.0, atol=1e-10, rtol=0.0)

    with CLAPEYRON_ROWS.open(newline="") as rows:
        (reference,) = csv.DictReader(rows)
    same(evidence, "biphenyl/Clapeyron/solubility", x_sat, float(reference["x_biphenyl"]), atol=0.0, rtol=1e-8)
