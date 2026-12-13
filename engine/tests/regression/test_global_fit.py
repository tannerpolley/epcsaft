"""Bounded native screens, local comparisons and manufactured association recovery."""
from dataclasses import replace
from math import exp
from struct import pack
from typing import Any

import pytest

from epcsaft import _core, regression as reg
from epcsaft.equilibrium import Pinned
from tests.native_inputs import HALITE_LN_K, HALITE_PARAMETERS, halite_in_water, held_parameters, parameters
from tests.regression.test_loss_prior import constant_rows, controls


def signature(result: reg.GlobalFitResult) -> tuple[Any, ...]:
    """Compare numerical outputs bit for bit, excluding elapsed times."""
    def bits(values: list[float]) -> bytes:
        return pack(f"{len(values)}d", *values)

    samples = [(bits(s.point), None if s.cost is None else pack("d", s.cost), s.stage, s.status, s.cause)
               for s in result.samples]
    polishes = []
    for record in result.polished:
        f = record.fit
        polishes.append((record.sample, record.declared_start, f.status, f.termination, f.usable, f.acceptance,
                         f.statuses, f.iterations, f.residual_evaluations, f.jacobian_evaluations, f.trial_failures,
                         bits([f.initial_cost, f.final_cost, f.data_cost, f.prior_cost, *f.optimizer, *f.physical,
                               *f.predictions, *f.residuals, *f.weighted_residuals, *f.optimizer_jacobian,
                               *f.objective_gradient, *f.iteration_costs, *f.covariance.optimizer])))
    return (samples, bits(result.generations), result.de_status, result.selected, polishes, result.best_index,
            [(m.members, m.best, pack("d", m.cost)) for m in result.minima], result.budget_stop,
            result.screen_evaluations, result.polish_evaluations, result.declared_start_guarantee_established)


def test_escape_zero_association_strength(evidence: Any) -> None:
    # At zero energy and volume both derivatives of kappa * expm1(epsilon / T) vanish.
    p = parameters(((18.0153, 1.2047, 2.7927, 353.95),),
                   pairs=(("association_energy_over_k", (0, 1), 0.0), ("association_volume", (0, 1), 0.0)),
                   sites=((0, 0), (1, 1)))
    pair = (("s0", "site0"), ("s0", "site1"))
    coordinates = [reg.coordinate(p, [(family, pair, 1.0)], origin=0.0, scale=scale, bounds=(0.0, upper))
                   for family, scale, upper in (("association_energy_over_k", 1000.0, 3500.0),
                                                ("association_volume", 0.05, 0.1))]
    templates = [reg.density(p, t, 1e7, {"s0": 1.0}, phase="liquid", observed=1.0, form="log_ratio", mass_basis=False)
                 for t in (300.0, 350.0, 400.0, 450.0)]
    rows = _core.observations_at(p._native, coordinates, [2.4257, 0.9018], [], templates, [0.0] * 4)
    local = reg.fit(p, coordinates, rows, controls=controls())
    assert local.usable and local.optimizer == [0.0, 0.0] and local.optimizer_jacobian == [0.0] * 8
    assert local.final_cost > 0.0 and local.covariance.rank == 0
    search = reg.GlobalFitControls(reg.GlobalSampler.Sobol, 15, 42, None, 3, 0.05, 16, 100, 30.0)
    a, b = [reg.global_fit(p, coordinates, rows, controls=search, fit_controls=controls(workers=n)) for n in (1, 2)]
    assert signature(a) == signature(b)
    assert a.de_status == "not_requested" and a.screen_evaluations == 16 and a.budget_stop == "none"
    assert a.declared_start_guarantee_established and a.polished[0].declared_start
    assert a.polished[0].fit.final_cost == local.final_cost == a.samples[0].cost
    assert len(a.selected) == 3 and [r.sample for r in a.polished] == [0, *a.selected]
    best = a.best
    assert best is not None and best.usable and best.status == "converged" and best.covariance.rank == 2
    assert best.final_cost < local.final_cost and best.physical == pytest.approx([2425.7, 0.04509], rel=1e-6)
    recovered, stationary = a.minima
    assert recovered.cost == best.final_cost and recovered.best == a.best_index
    assert sorted(recovered.members) == [1, 2, 3] and stationary.members == [0]
    evidence.observe("global/association", local_cost=local.final_cost, local_residuals=local.residuals,
                     local_rank=local.covariance.rank, recovered=best.physical, rank=best.covariance.rank,
                     cost=best.final_cost, residuals=best.residuals, workers=[1, 2], selected=a.selected)


def test_robust_screen_prior_and_seeded_evolution(evidence: Any) -> None:
    p, c, rows = constant_rows([0, 0, 0, 0, 10])
    priors = [reg.GaussianPrior([0], [1.0], [1.0])]
    search = reg.GlobalFitControls(reg.GlobalSampler.LatinHypercube, 9, 42,
                                   reg.DifferentialEvolution(4, 3, 0.75, 0.85), 4, 0.01, 22, 100, 30.0)
    a, repeat, b = [reg.global_fit(p, [c], rows, controls=search, fit_controls=controls(reg.LossKind.Huber, workers=n),
                                   priors=priors) for n in (1, 1, 2)]
    assert signature(a) == signature(repeat) == signature(b)
    assert a.de_status == "completed" and a.budget_stop == "none" and a.reproducible
    assert a.screen_evaluations == len(a.samples) == 22 and len(a.generations) == 3
    assert [s.stage for s in a.samples] == ["screened"] * 10 + ["evolved"] * 12
    assert a.samples[0].cost == 10.0  # Huber at 10 gives 9.5 and the prior contributes 0.5.
    for record in a.polished:
        assert record.sample is not None and a.samples[record.sample].cost == record.fit.initial_cost
    assert a.polish_evaluations == sum(r.fit.residual_evaluations + r.fit.jacobian_evaluations for r in a.polished)
    # In the quadratic region the score is 5q - 2. The cheapest rounded
    # objective need not be the polish with the smallest gradient.
    assert a.polished[0].fit.optimizer == pytest.approx([0.4], rel=1e-10)
    assert a.best is not None and a.best.final_cost == min(r.fit.final_cost for r in a.polished)
    assert a.best.final_cost == pytest.approx(9.6, rel=1e-10)
    evidence.observe("global/robust", selected=a.selected, costs=a.generations, best=a.best.optimizer,
                     screen=a.screen_evaluations, polish=a.polish_evaluations, workers=[1, 2])


def test_screen_and_polish_budgets_are_independent(evidence: Any) -> None:
    p, c, rows = constant_rows([3.0, 5.0])
    fit_controls = controls()
    fit_controls.maximum_iterations = 1
    local = reg.fit(p, [c], rows, controls=fit_controls)
    search = reg.GlobalFitControls(reg.GlobalSampler.Sobol, 7, 42, reg.DifferentialEvolution(4, 2, 2.0, 0.0),
                                   2, 0.0, 3, 1, 30.0)
    result = reg.global_fit(p, [c], rows, controls=search, fit_controls=controls())
    assert result.de_status == "insufficient_population" and result.de_requested_population == 4
    assert result.successful_screen_samples == 3 and result.budget_stop == "evaluations"
    assert result.declared_start_guarantee_established and result.polished[0].fit.final_cost == local.final_cost
    assert result.best is not None and result.best.usable and result.best.final_cost <= local.final_cost
    assert result.best.status == "limit_reached" and not result.minima
    assert all(r.fit.iterations == 1 for r in result.polished)
    assert result.selected == [2]  # Samples 0 and 1 both equal the reserved start.
    assert len(result.polished) == 1 + len(result.selected)

    # Exhaust wall time in a large streaming design, before the dedicated polish.
    timed = reg.GlobalFitControls(reg.GlobalSampler.Sobol, 10**8, 42, None, 1, 0.0, 10**8, 100, 0.01)
    partial = reg.global_fit(p, [c], rows, controls=timed, fit_controls=controls())
    assert partial.budget_stop == "time" and not partial.reproducible
    assert not partial.declared_start_guarantee_established and partial.best is None and not partial.polished
    assert len(partial.samples) == partial.screen_evaluations
    evidence.observe("global/budgets", partial=partial.screen_evaluations, stop=partial.budget_stop,
                     guarantee=partial.declared_start_guarantee_established, local=local.final_cost,
                     best=result.best.final_cost, termination=result.best.termination)


def test_values_survive_unavailable_temperature_action(evidence: Any) -> None:
    p = held_parameters()
    problem = halite_in_water(5.0, Pinned(0.0))
    solid = replace(problem.solids[0], correlation=None, equilibrium_constant=exp(HALITE_LN_K))
    row = reg.observation(p, "solid_saturation_index", replace(problem, solids=[solid]), phase=solid.name,
                          observed=0.0, form="difference", scale=1.0)
    c = reg.coordinate(p, [("dispersion_energy_over_k", "sodium-cation", 1.0)], origin=HALITE_PARAMETERS[0][2], scale=10.0,
                       bounds=(210.0, 250.0))
    uncertainty = reg.MeasurementUncertainty()
    temperature = reg.measured_input(p, "temperature", sigma=1.0, bounds=(290.0, 310.0), unit="K")
    uncertainty.groups = [reg.measurement_group(p, [0], [temperature])]
    uncertainty.output_sigma = [0.02]
    search = reg.GlobalFitControls(reg.GlobalSampler.Sobol, 3, 42, None, 1, 0.01, 4, 10, 30.0)
    result = reg.global_fit(p, [c], [row], controls=search, fit_controls=controls(), uncertainty=uncertainty)
    assert result.successful_screen_samples == 4 and len(result.polished) == 2
    assert all(s.status == reg.ObservationStatus.Available and s.cost is not None and len(s.point) == 2
               for s in result.samples)
    for polish in result.polished:
        failure, = polish.fit.failures
        assert failure.status == reg.ObservationStatus.ActionUnavailable and "no admitted ln K temperature slope" in failure.message
    assert result.best is None and not result.minima and not result.declared_start_guarantee_established
    evidence.observe("global/value-only", costs=[s.cost for s in result.samples], cause=failure.message)


def test_no_successful_screen_keeps_declared_attempt() -> None:
    # Finite observations whose squared residual overflows the objective.
    p, c, rows = constant_rows([1e200])
    search = reg.GlobalFitControls(reg.GlobalSampler.Sobol, 3, 42, reg.DifferentialEvolution(4, 1, 1.0, 0.5),
                                   2, 0.0, 4, 10, 30.0)
    result = reg.global_fit(p, [c], rows, controls=search, fit_controls=controls())
    assert result.de_status == "insufficient_population" and result.successful_screen_samples == 0
    assert len(result.samples) == 4 and result.selected == []
    assert all(s.cost is None and s.status == reg.ObservationStatus.Nonfinite and "cost" in s.cause for s in result.samples)
    attempt, = result.polished
    assert attempt.declared_start and not attempt.fit.usable and result.best is None


def test_refused_controls_and_bounds() -> None:
    p, c, rows = constant_rows([1.0, 2.0])

    def search(**overrides: Any) -> reg.GlobalFitControls:
        defaults: dict[str, Any] = dict(sampler=reg.GlobalSampler.Sobol, sample_count=4, seed=0, de=None,
                                       polish_count=1, cluster_distance=0.01, screen_evaluation_budget=5,
                                       maximum_iterations=100, maximum_elapsed_time_seconds=30.0)
        return reg.GlobalFitControls(**(defaults | overrides))

    invalid: list[tuple[str, dict[str, Any]]] = [
        ("population", dict(de=reg.DifferentialEvolution(3, 1, 1.0, 0.0))),
        ("differential_weight", dict(de=reg.DifferentialEvolution(4, 1, 0.0, 0.0))),
        ("crossover", dict(de=reg.DifferentialEvolution(4, 1, 1.0, 1.1))),
        ("cluster_distance", dict(cluster_distance=-1.0)),
        ("maximum_iterations", dict(maximum_iterations=0)),
        ("maximum_elapsed_time_seconds", dict(maximum_elapsed_time_seconds=float("nan"))),
    ]
    for message, changes in invalid:
        with pytest.raises(ValueError, match=message):
            reg.global_fit(p, [c], rows, controls=search(**changes), fit_controls=controls())
    with pytest.raises(ValueError, match="minimax"):
        reg.global_fit(p, [c], rows, controls=search(), fit_controls=controls(), minimax=reg.MinimaxRequest())
    c.upper = float("inf")
    with pytest.raises(ValueError, match="coordinate 0"):
        reg.global_fit(p, [c], rows, controls=search(), fit_controls=controls())
