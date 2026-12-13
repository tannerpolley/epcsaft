"""Native transport, phase/reaction order and unavailable-state causes."""
import math
from dataclasses import replace
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture
from epcsaft.equilibrium import (
    Amounts, DrivingForceStatus as Status, IdealMoleFraction, NeutralReference, Phase, PhaseSnapshot, Problem,
    Reaction, ReactionLogPolynomial, ReactionReference, ReferenceSourceBasis as Basis, phase_transfer_driving_force,
    reaction_activities, reaction_affinity, solve_equilibrium,
)
from tests.native_inputs import ETHANE, aqueous_electrolyte, parameters, same


def test_reaction_activities() -> None:
    model = IdealMoleFraction(["A", "B", "C"], [0, 0, 0])
    problem = Problem(T=300, P=100000, phases=[Phase("L", kind="liquid")], feed=Amounts({"A": 1}),
                      reactions=[Reaction({"A": -1, "B": 1}, equilibrium_constant=2)])
    result = solve_equilibrium(model, problem)
    row, = reaction_activities(model, result)
    assert (row.phase_index, row.reaction_index, row.basis) == (0, 0, "ideal-mole-fraction")
    assert row.species.activities == result.mole_fractions
    assert row.species.activities[2] == 0 and row.species.log_activities[2] == -float("inf")
    assert row.species.causes == ["", "", ""] and row.log_quotient is not None and not row.cause
    assert row.log_pressure_quotient is None and row.log_pressure_quotient_actions == [] and not row.pressure_cause
    with pytest.raises(ValueError, match="model/result mismatch"):
        reaction_activities(IdealMoleFraction(["A", "B", "C"], [0, 0, 0]), result)


@pytest.mark.parametrize("k,q", [(1., 0.1), (2., 0.2), (2., 2.)])
def test_signed_affinity(evidence: Any, k: float, q: float) -> None:
    model = IdealMoleFraction(["A", "B"], [0, 0])
    phase = PhaseSnapshot(T=300, P=1e5, kind="liquid", x={"B": q/(1+q), "A": 1/(1+q)})
    for sign in (1, -1):
        law = Reaction({"A": -sign, "B": sign}, equilibrium_constant=k**sign)
        result = reaction_affinity(model, phase, law, conserved_rows=[{"A": 1, "B": 1}])
        assert result.status == Status.Available and not result.cause
        expected = sign * math.log(k/q)
        same(evidence, f"affinity/{k}/{q}/{sign}", result.affinity_over_rt, expected)
        same(evidence, f"affinity-J/{k}/{q}/{sign}", result.affinity_j_per_mol, R * phase.T * expected, atol=1e-10)


def test_snapshot_admission() -> None:
    ideal = IdealMoleFraction(["A", "B"], [0, 0])
    phase = PhaseSnapshot(T=300, P=1e5, kind="liquid", x=[1, 0], support=["A"])
    law = Reaction({"A": -1, "B": 1}, equilibrium_constant=2)
    rows = [{"A": 1., "B": 1.}]
    result = reaction_affinity(ideal, phase, law, conserved_rows=rows)
    assert result.status == Status.SpeciesUnavailable and result.cause and result.affinity_over_rt is None
    with pytest.raises(ValueError, match="balance"):
        reaction_affinity(ideal, phase, law, conserved_rows=[{"A": 1, "B": 2}])
    with pytest.raises(ValueError, match="conserved"):
        reaction_affinity(ideal, phase, law, conserved_rows=[])
    with pytest.raises(ValueError, match="nonzero"):
        reaction_affinity(ideal, phase, Reaction({}, equilibrium_constant=1), conserved_rows=rows)
    with pytest.raises(ValueError, match="outside"):
        reaction_affinity(ideal, replace(phase, x=[0.5, 0.5]), law, conserved_rows=rows)
    with pytest.raises(ValueError, match="sum"):
        reaction_affinity(ideal, replace(phase, x=[0.5, 0]), law, conserved_rows=rows)
    charged = IdealMoleFraction(["A", "B"], [1, -1])
    assert reaction_affinity(charged, replace(phase, x=[0.5, 0.5], support=None), law,
                             conserved_rows=rows).status == Status.GaugeDependent


def test_affinity_reference_conversion(evidence: Any) -> None:
    model = Mixture(parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.0)]))
    phase = PhaseSnapshot(T=260, P=3e6, kind="liquid", x=(0.5, 0.5))
    nu = {"s0": -2., "s1": 1.}
    rows = [{"s0": 1., "s1": 2.}]
    ref = NeutralReference(solvent="s0", solute_molality_ratios={"s1": 1.}, standard_molality_mol_per_kg=1.)
    phi = model.state(phase.T, P=phase.P, phase="liquid", x=phase.x).log_fugacity_coefficient
    assert phi is not None and phi[0] is not None
    contraction = -phi[0] - math.log(phase.P / (R * phase.T))
    assert abs(contraction) > 1
    target = -R * phase.T * (math.log(0.3) + contraction)
    density = Reaction(nu, affinity_j_per_mol=target)
    for basis, k in ((Basis.RawMoleFractionInfiniteDilution, 0.3),
                     (Basis.CommonMolalityInfiniteDilution, 0.3 / (ETHANE[0] / 1000))):
        law = Reaction(nu, correlation=ReactionLogPolynomial(math.log(k), 0., 0., 0., 300., 250., 350., "analytic-source"),
                       reference=ReactionReference(basis))
        missing = reaction_affinity(model, phase, law, conserved_rows=rows)
        assert missing.status == Status.StandardUnavailable and missing.cause
        result = reaction_affinity(model, phase, law, conserved_rows=rows, neutral_reference=ref)
        same(evidence, f"affinity/{basis}", result.affinity_over_rt, math.log(0.3 / 2), rtol=1e-10)
    same(evidence, "affinity/density", reaction_affinity(model, phase, density, conserved_rows=rows).affinity_over_rt,
         math.log(0.3 / 2), rtol=1e-10)


def test_neutral_transfer(evidence: Any) -> None:
    model = Mixture(aqueous_electrolyte())
    donor = PhaseSnapshot(T=298.15, P=2e5, kind="liquid", x=(0.8, 0.1, 0.1))
    receiver = replace(donor, P=1e5, x=(0.9, 0.05, 0.05))
    salt = {"s1": 1., "s2": 1.}
    result = phase_transfer_driving_force(model, donor, receiver, salt)
    assert result.status == Status.Available and result.affinity_over_rt is not None

    def shifted(phase: PhaseSnapshot, gauge: float) -> float:
        phi = model.state(phase.T, P=phase.P, x=phase.x, phase="liquid").log_fugacity_coefficient
        assert phi is not None and phi[1] is not None and phi[2] is not None
        assert isinstance(phase.x, tuple)
        return (math.log(phase.P * phase.x[1]) + phi[1] + gauge) + (math.log(phase.P * phase.x[2]) + phi[2] - gauge)

    same(evidence, "transfer/salt", result.affinity_over_rt, shifted(donor, 3.) - shifted(receiver, -2.), rtol=1e-10)
    assert phase_transfer_driving_force(model, donor, receiver, {"s1": 1}).status == Status.GaugeDependent
    mismatch = phase_transfer_driving_force(model, donor, replace(receiver, standard_state_id="other"), salt)
    assert mismatch.status == Status.StandardUnavailable and mismatch.cause
    with pytest.raises(ValueError, match="temperature"):
        phase_transfer_driving_force(model, donor, replace(receiver, T=300), salt)


def test_molarity_snapshot_uses_phase_inventory() -> None:
    model = IdealMoleFraction(["A", "B"], [0, 0], activity_basis="molarity", solution_volume_m3=0.001)
    phase = PhaseSnapshot(T=300, P=1e5, kind="liquid", x=[0.5, 0.5])
    law = Reaction({"A": -2, "B": 1}, equilibrium_constant=1)
    rows = [{"A": 1., "B": 2.}]
    with pytest.raises(ValueError, match="absolute mol"):
        reaction_affinity(model, phase, law, conserved_rows=rows)
    for amount, reduced in ((2., 0.), (4., math.log(2.))):
        force = reaction_affinity(model, replace(phase, amount_mol=amount), law, conserved_rows=rows)
        assert force.affinity_over_rt == pytest.approx(reduced, abs=1e-12, rel=1e-10)
