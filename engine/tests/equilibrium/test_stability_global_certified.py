"""Opt-in searches preserve finite evidence and distinguish interval proofs."""

import math

from epcsaft import Mixture, Pure, _core, equilibrium as eq
from tests.native_inputs import ETHANE, parameters


METHANE = (16.043, 1., 3.7039, 150.03)


def test_global_preserves_full_and_charges_only_extra_work() -> None:
    model = Mixture(parameters((METHANE, ETHANE), [("k_ij", (0, 1), 0.)]))
    problem = eq.Problem(T=300., P=1.e5, phases=[eq.Phase("V", kind="vapor")],
                         feed=eq.Amounts({"s0": .5, "s1": .5}))
    compiled = eq.compile_problem(model, problem)
    parent = eq.solve_equilibrium(model, problem)
    default = eq.stability_test(compiled, parent)
    assert default.completed and default.descent == "no_witness"
    limited = eq.stability_test_global(compiled, parent, restarts=0, iterations=10, evaluations=10)
    assert limited.exhausted and limited.restarts == limited.iterations == limited.evaluations == 0
    assert limited.full.work == default.work
    assert limited.full.evidence_counts() == default.evidence_counts()
    assert limited.full.parent_coordinates == default.parent_coordinates
    assert limited.full.descent == default.descent
    search = eq.stability_test_global(compiled, parent, restarts=1, iterations=10, evaluations=10)
    assert search.restarts == 1 and search.exhausted
    assert 0 < search.evaluations <= 10 and 0 <= search.iterations <= 10
    assert 0 <= search.unresolved <= search.restarts
    assert search.additional_witnesses == []


def test_global_recovers_liquid_descent_from_one_full_start() -> None:
    # Same deliberately immiscible binary as the native S12 qualification.
    model = Mixture(parameters((METHANE, ETHANE), [("k_ij", (0, 1), .5)]))
    problem = eq.Problem(T=135., P=5.e6, phases=[eq.Phase("L", kind="liquid")],
                         feed=eq.Amounts({"s0": 1., "s1": 1.}))
    compiled = eq.compile_problem(model, problem)
    parent = eq.solve_equilibrium(model, problem)
    options = eq.StabilityOptions()
    options.trials = problem._native(model).phases
    options.trial_budget = 1
    search = eq.stability_test_global(compiled, parent, options, restarts=8, iterations=2048, evaluations=4096)
    assert len(search.full.trials) == 1 and not search.full.witnesses
    assert search.additional_witnesses
    for trial in search.additional_witnesses:
        assert trial.resolved_descent and trial.quantities["tpd_over_rt"] < 0
        optimizer = trial.optimizer
        assert isinstance(optimizer, _core.StabilityOptimizer) and optimizer.success
        assert optimizer.iterations == trial.quantities["tangent_plane_iterations"]
        assert optimizer.evaluations == trial.quantities["tangent_plane_evaluations"]


def test_interval_proof_requires_complete_coverage() -> None:
    model = Pure.from_name("methane", packet="feos-gross-sadowski-2001/1")
    density = model.state(300., P=1.e5, phase="vapor").molar_density
    small = eq.stability_test_certified(model, 300., 1.e5, [1.], density, boxes=1)
    assert small.verdict == "undecided"
    assert small.remaining_boxes is not None and small.remaining_boxes > 0
    assert small.lower_bound is not None and math.isfinite(small.lower_bound) and small.lower_bound < 0
    proof = eq.stability_test_certified(model, 300., 1.e5, [1.], density, boxes=4096)
    assert proof.verdict == "certified_stable"
    assert proof.boxes is not None and 1 < proof.boxes <= 4096
    assert proof.delta is not None and math.isfinite(proof.delta)
    assert proof.lower_bound is not None and proof.lower_bound >= -proof.delta


def test_interval_witness_against_metastable_liquid() -> None:
    model = Pure.from_name("methane", packet="feos-gross-sadowski-2001/1")
    liquid = model.state(140., P=1.e5, phase="liquid").molar_density
    vapor = model.state(140., P=1.e5, phase="vapor").molar_density
    proof = eq.stability_test_certified(model, 140., 1.e5, [1.], liquid, boxes=1, candidates=[[vapor]])
    assert proof.verdict == "certified_unstable" and proof.rho == [vapor]
    assert isinstance(proof.distance, eq.StabilityInterval)
    assert proof.distance.lower <= proof.distance.upper < 0


def test_interval_refusals_are_explicit() -> None:
    methanol = Pure.from_name("methanol", packet="feos-gross-sadowski-2002/1")
    refused = eq.stability_test_certified(methanol, 300., 1.e5, [1.], 40., boxes=1)
    assert refused.verdict == "unsupported" and refused.reason == "Association"
    methane = Pure.from_name("methane", packet="feos-gross-sadowski-2001/1")
    invalid = eq.stability_test_certified(methane, 300., 1.e5, [0.], 40., boxes=1)
    assert invalid.verdict == "invalid_input" and invalid.lower_bound is None
