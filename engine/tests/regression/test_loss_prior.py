"""Transport of the native robust objective, prior and information evidence."""
from math import log, sqrt
from typing import Any

import pytest

from epcsaft import Parameters, regression as reg
from epcsaft.equilibrium import Amounts, Phase, Problem, Reaction
from tests.native_inputs import ETHANE, parameters


def constant_rows(values: list[float]) -> tuple[Parameters, reg.Coordinate, list[reg.Observation]]:
    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    problem = Problem(T=300.0, P=5e6, phases=[Phase("L", kind="liquid")], feed=Amounts({"s0": 0.5, "s1": 0.5}),
                      reactions=[Reaction({"s0": -1.0, "s1": 1.0}, name="law", equilibrium_constant=1.0)])
    rows = []
    for value in values:
        row = reg.observation(p, "pressure", problem, observed=value, form="difference", scale=1.0, mass_basis=False)
        row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
        rows.append(row)
    coordinate = reg.reaction_coordinate("law", "a", origin=0.0, scale=1.0, bounds=(-20.0, 20.0))
    return p, coordinate, rows


def controls(kind: reg.LossKind = reg.LossKind.None_, scale: float = 1.0, workers: int = 1) -> reg.FitControls:
    return reg.FitControls(maximum_iterations=100, maximum_elapsed_time_seconds=30.0, workers=workers,
                           function_tolerance=1e-16, parameter_tolerance=1e-15, loss=reg.FitLoss(kind, scale))


@pytest.mark.parametrize(("kind", "scale", "label"), [
    (reg.LossKind.None_, 0.0, "likelihood"),
    (reg.LossKind.Huber, 1.0, "likelihood"),
    (reg.LossKind.SoftLOne, 1.0, "likelihood"),
    (reg.LossKind.Cauchy, 1.25, "likelihood"),
    (reg.LossKind.Cauchy, 1.0, "robust_score"),
    (reg.LossKind.Cauchy, 0.9, "robust_score"),
    (reg.LossKind.Arctan, 1.0, "robust_score"),
])
def test_target_kind(kind: reg.LossKind, scale: float, label: str) -> None:
    p, coordinate, rows = constant_rows([-0.2, 0.2])
    ordinary = reg.fit(p, [coordinate], rows, controls=controls(kind, scale))
    assert ordinary.usable and ordinary.covariance.status == "available"
    assert ordinary.target_kind == label
    assert ("no likelihood meaning" in ordinary.covariance.assumption) == (label == "robust_score")
    prior = reg.GaussianPrior([0], [0.0], [1.0], [[1.0]])
    penalized = reg.fit(p, [coordinate], rows, priors=[prior], controls=controls(kind, scale))
    assert penalized.usable and penalized.covariance.status == "available"
    assert penalized.target_kind == ("posterior" if label == "likelihood" else "generalized_posterior")
    assert penalized.covariance.variance_factor is None
    assert penalized.covariance.prior_variance_ratio == penalized.covariance.prior_contrast_variance_ratio


def test_robust_prior_fit_and_refits_have_worker_identity(evidence: Any) -> None:
    p, coordinate, rows = constant_rows([0, 0, 0, 0, 10])
    priors = [reg.GaussianPrior([0], [0.0], [1.0])]
    groups = list(range(len(rows)))
    fits = [reg.fit(p, [coordinate], rows, priors=priors, groups=groups,
                    controls=controls(reg.LossKind.Huber, workers=workers)) for workers in (1, 2)]
    a, b = fits
    assert a.usable and b.usable and a.status == b.status == "converged"
    assert (a.optimizer, a.predictions, a.initial_cost, a.final_cost, a.data_cost, a.prior_cost) == (
        b.optimizer, b.predictions, b.initial_cost, b.final_cost, b.data_cost, b.prior_cost)
    assert (a.residuals, a.weighted_residuals, a.optimizer_jacobian, a.robust_weights, a.objective_gradient) == (
        b.residuals, b.weighted_residuals, b.optimizer_jacobian, b.robust_weights, b.objective_gradient)
    assert (a.statuses, a.iterations, a.residual_evaluations, a.jacobian_evaluations, a.trial_failures) == (
        b.statuses, b.iterations, b.residual_evaluations, b.jacobian_evaluations, b.trial_failures)
    assert a.covariance.optimizer == b.covariance.optimizer
    assert a.covariance.sandwich_optimizer == b.covariance.sandwich_optimizer
    assert a.optimizer[0] == pytest.approx(0.2, rel=1e-10)
    assert a.objective_gradient == pytest.approx([0.0], abs=1e-12)
    assert a.covariance.optimizer[0] == pytest.approx(0.2, rel=1e-10)
    assert a.prior_cost == pytest.approx(0.5 * a.optimizer[0] ** 2, rel=1e-10)
    assert a.robust_weights == pytest.approx([1, 1, 1, 1, 1 / 9.8], rel=1e-10)

    draws = [[1, 1, 1, 1, 2], [0, 2, 1, 1, 2]]
    # The two draws have the same analytic optimum. The declared point is stationary
    # only when replication scales the loss outside its argument.
    refits = [reg.fit(p, [coordinate], rows, priors=priors, groups=groups, starts=[[0.4]], bootstrap=(base, draws, [0.9]),
                      controls=controls(reg.LossKind.Huber, workers=workers)) for workers, base in enumerate(fits, 1)]
    for first, second in zip(refits[0].records, refits[1].records, strict=True):
        assert first.status == second.status and first.multiplicities == second.multiplicities
        assert first.selected_start == second.selected_start == 0
        left, right = first.starts[0], second.starts[0]
        assert left.usable and right.usable
        assert (left.optimizer, left.cost, left.rank, left.iterations, left.residual_evaluations, left.jacobian_evaluations) == (
            right.optimizer, right.cost, right.rank, right.iterations, right.residual_evaluations, right.jacobian_evaluations)
    assert refits[0].records[0].starts[0].optimizer[0] == pytest.approx(0.4, rel=1e-10)
    assert refits[0].records[1].starts[0].optimizer[0] == pytest.approx(0.4, rel=1e-10)
    evidence.observe("robust-workers", optimizer=a.optimizer, cost=a.final_cost, downweight=a.robust_weights[-1],
                     covariance=a.covariance.optimizer, sandwich=a.covariance.sandwich_optimizer, workers=(1, 2))


def test_huber_sandwich_to_model_standard_error_ratio() -> None:
    p, coordinate, rows = constant_rows([0, 0, 0, 0, 10])
    fitted = reg.fit(p, [coordinate], rows, controls=controls(reg.LossKind.Huber), prediction_rows=rows[:1])
    assert fitted.covariance.variance_factor is None
    prediction = fitted.prediction_uncertainty[0]
    assert prediction.variance == pytest.approx(0.25, rel=1e-10)
    assert prediction.sandwich_variance == pytest.approx(0.078125, rel=1e-10)
    assert fitted.covariance.sandwich_se_ratio == pytest.approx([sqrt(0.078125 / 0.25)], rel=1e-10)


def test_cauchy_bootstrap_excludes_the_stationary_maximum() -> None:
    p, coordinate, rows = constant_rows([-sqrt(3.0), sqrt(3.0)])
    fit_controls = controls(reg.LossKind.Cauchy)
    base, = reg.fit(p, [coordinate], rows, starts=[[0.1]], controls=fit_controls)
    assert base.optimizer == pytest.approx([sqrt(2.0)], rel=1e-10)
    assert base.final_cost == pytest.approx(log(12.0) / 2.0, rel=1e-10)
    result = reg.fit(p, [coordinate], rows, controls=fit_controls, groups=[0, 1], starts=[[0.0]],
                     bootstrap=(base, [[1, 1]], [0.9]))
    draw, = result.records
    attempt, = draw.starts
    assert attempt.status == "converged" and attempt.usable and attempt.rank == 1
    assert attempt.optimizer == [0.0] and attempt.projected_gradient_norm == 0.0
    assert attempt.cost == pytest.approx(log(4.0), rel=1e-10)
    assert draw.selected_start is None and result.missing == 1
    assert draw.status == "negative_curvature"
    assert attempt.covariance_status == "indefinite_information" and attempt.negative_curvature


@pytest.mark.parametrize(("second_scale", "covariance_status"), [(0.01, "available"), (1.0, "indefinite_information")])
def test_cauchy_bootstrap_keeps_an_affine_minimum_after_rescaling(
    second_scale: float, covariance_status: str,
) -> None:
    p, coordinate, rows = constant_rows([-10.0, 10.0])
    for row in rows:
        row.scale = 0.01
    other = reg.coordinate(p, [("k_ij", ("s0", "s1"), 1.0)], origin=0.0, scale=second_scale)
    # At the origin the physical Hessian is diag(0.98000006, 4e28).
    priors = [reg.GaussianPrior([0], [0.0], [1.0]), reg.GaussianPrior([1], [0.0], [2.5e-29])]
    coordinates, fit_controls = [coordinate, other], controls(reg.LossKind.Cauchy)
    base = reg.fit(p, coordinates, rows, priors=priors, controls=fit_controls)
    result = reg.fit(p, coordinates, rows, priors=priors, controls=fit_controls, groups=[0, 1], starts=[[0.0, 0.0]],
                     bootstrap=(base, [[1, 1]], [0.9]))
    draw, = result.records
    attempt, = draw.starts
    assert attempt.status == "converged" and attempt.usable and attempt.rank == 2
    assert attempt.optimizer == [0.0, 0.0] and attempt.projected_gradient_norm == 0.0
    assert attempt.covariance_status == covariance_status
    assert draw.status == "estimate" and draw.selected_start == 0 and result.missing == 0
    assert not attempt.negative_curvature


def test_cauchy_bootstrap_keeps_a_nonlinear_minimum_with_indefinite_information() -> None:
    p, coordinate, rows = constant_rows([0.0])
    row = rows[0]
    row.kind, row.species = reg.ObservationKind.PhaseMoleFraction, [1]
    # Identical components give x1 = exp(a) / (1 + exp(a)). At x1 = 0.7 the
    # linearized information is -0.01175 and the exact Hessian is +0.18735.
    x, z, prior_variance = 0.7, -1.1, 32.0
    start = log(x / (1.0 - x))
    row.scale = x * (1.0 - x)
    row.observed = x - z * row.scale
    prior = reg.GaussianPrior([0], [start + prior_variance * z / (1.0 + z * z)], [prior_variance])
    fit_controls = controls(reg.LossKind.Cauchy)
    base, = reg.fit(p, [coordinate], rows, priors=[prior], starts=[[start]], controls=fit_controls)
    result = reg.fit(p, [coordinate], rows, priors=[prior], starts=[[start]], controls=fit_controls,
                     groups=[0], bootstrap=(base, [[1]], [0.9]))
    draw, = result.records
    attempt, = draw.starts
    assert attempt.optimizer == pytest.approx([start], rel=1e-10)
    assert attempt.covariance_status == "indefinite_information" and not attempt.negative_curvature
    assert attempt.information_margin is not None and attempt.information_margin < 0.0
    assert draw.status == "estimate" and draw.selected_start == 0 and result.missing == 0


def test_cauchy_negative_curvature_keeps_rank_and_withholds_matrices() -> None:
    p, coordinate, rows = constant_rows([-3.0**0.5, 3.0**0.5])
    fitted = reg.fit(p, [coordinate], rows, controls=controls(reg.LossKind.Cauchy))
    assert fitted.usable and fitted.covariance.rank == fitted.covariance.data_rank == 1
    assert fitted.covariance.status == "indefinite_information"
    assert fitted.covariance.optimizer == fitted.covariance.physical == []
    assert fitted.covariance.sandwich_optimizer == fitted.covariance.sandwich_physical == []
