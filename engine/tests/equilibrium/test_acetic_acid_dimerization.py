"""Acetic-acid monomer–dimer bubble fixture on the EOS density standard."""
import math
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, equilibrium as eq
from tests.native_inputs import parameters, same


@pytest.mark.release
def test_acetic_acid_dimerization_at_vapor_incipience(evidence: Any) -> None:
    # Gross–Sadowski (2002), Table 1 HAc PC-SAFT row, DOI 10.1021/ie010954d.
    mass, segments, sigma, epsilon = 60.05196, 1.3403, 3.8582, 211.59
    # The dimer and K are manufactured. The dimer has twice the monomer's
    # mass and segment count and no open association sites.
    model = Mixture(parameters(
        ((mass, segments, sigma, epsilon), (2 * mass, 2 * segments, sigma, epsilon)),
        (("k_ij", (0, 1), 0.), ("association_energy_over_k", (0, 1), 3044.4),
         ("association_volume", (0, 1), .07555)),
        sites=((0, 0), (1, 1)),
    ))
    monomer, dimer = model.component_ids
    T, criterion = 323.15, 1e-10
    fractions = []
    for K in (.005, .01):
        problem = eq.Problem(
            T=T, P=eq.Free(8000.), feed=eq.Amounts({monomer: 1., dimer: 0.}), row_tolerance=criterion,
            phases=[eq.Phase("L", kind="liquid", composition_guess=(.8, .2)),
                    eq.Phase("V", kind="vapor", amount=eq.Pinned(0.), composition_guess=(.8, .2))],
            reactions=[eq.Reaction({monomer: -2., dimer: 1.}, equilibrium_constant=K)],
        )
        result = eq.solve_equilibrium(model, problem)
        assert result.success and result.requested_tolerance_met, (result.message, result.classified_residuals)
        assert result.pressure is not None and result.amounts[1] == 0.
        assert result.molar_densities[0] > result.molar_densities[1]
        evidence.observe(f"acetic-acid/{K}/pressure", model=result.pressure, unit="Pa")
        activities = []
        amounts = [0., 0.]
        for phase, branch in enumerate(("liquid", "vapor")):
            x = result.phase_mole_fractions(phase)
            state = model.state(T, P=result.pressure, x=x, phase=branch)
            assert state.log_fugacity_coefficient is not None
            log_a = [math.log(y * result.pressure / (R * T)) + phi
                     for y, phi in zip(x, state.log_fugacity_coefficient, strict=True) if phi is not None]
            assert len(log_a) == 2
            same(evidence, f"acetic-acid/{K}/{branch}/affinity", log_a[1] - 2 * log_a[0], math.log(K),
                 criterion, 0., x=x, density=state.molar_density)
            activities.append(log_a)
            for i, y in enumerate(x):
                amounts[i] += y * result.amounts[phase]
        for i, (liquid, vapor) in enumerate(zip(*activities, strict=True)):
            same(evidence, f"acetic-acid/{K}/log-fugacity/{i}", liquid, vapor, criterion, 0.)
        # One AcOH moiety carries C2H4O2, and one dimer carries two moieties.
        for quantity, count in (("AcOH", 1), ("C", 2), ("H", 4), ("O", 2)):
            same(evidence, f"acetic-acid/{K}/balance/{quantity}",
                 count * (amounts[0] + 2 * amounts[1]), float(count), 0., criterion)
        fractions.append([result.phase_mole_fractions(i)[1] for i in (0, 1)])
    for branch, low, high in zip(("liquid", "vapor"), *fractions, strict=True):
        evidence.observe(f"acetic-acid/{branch}/dimer-response", low_K=low, high_K=high, difference=high-low)
        assert high > low
