"""Public log-target and local design falsifiers."""
from math import log, log1p, sqrt
from struct import pack
from typing import Any

import pytest

from epcsaft import ParameterError, Parameters, regression as reg
from epcsaft.equilibrium import Amounts, EOS_STANDARD_STATE_ID, Phase, Problem, Reaction, ReactionLogPolynomial
from tests.native_inputs import ETHANE, parameters
from tests.regression.test_loss_prior import constant_rows, controls


def law_rows(temperatures: list[float]) -> tuple[Parameters, list[reg.Coordinate], list[reg.Observation]]:
    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    law = ReactionLogPolynomial(0.0, 0.0, 0.0, 0.0, 300.0, 140.0, 610.0, EOS_STANDARD_STATE_ID)
    reaction = Reaction({"s0": -1.0, "s1": 1.0}, name="law", correlation=law)
    rows = []
    for temperature in temperatures:
        problem = Problem(T=temperature, P=5e6, phases=[Phase("V", kind="vapor")],
                          feed=Amounts({"s0": 0.5, "s1": 0.5}), reactions=[reaction])
        row = reg.observation(p, "pressure", problem, observed=0.0, form="difference", scale=1.0)
        row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
        rows.append(row)
    coordinates = [
        reg.reaction_coordinate("law", "a", origin=0.0, scale=1.0, bounds=(-2.0, 2.0)),
        reg.reaction_coordinate("law", "c", origin=0.0, scale=1 / log(2.0)),
    ]
    return p, coordinates, rows


@pytest.mark.parametrize(("loss", "scale", "proper"), [
    (reg.LossKind.None_, 0.0, True), (reg.LossKind.Huber, 1.0, True),
    (reg.LossKind.SoftLOne, 1.0, True), (reg.LossKind.Cauchy, 1.25, True),
    (reg.LossKind.Cauchy, 1.0, False), (reg.LossKind.Cauchy, 0.9, False),
    (reg.LossKind.Arctan, 1.0, False),
])
def test_target_kinds_and_gradient(loss: reg.LossKind, scale: float, proper: bool) -> None:
    p, coordinate, rows = constant_rows([0.5, 1.5])
    for priors in ([], [reg.GaussianPrior([0], [0.0], [2.0])]):
        evaluator = reg.log_target_evaluator(p, [coordinate], rows, controls=controls(loss, scale), priors=priors)
        result = evaluator([0.25])
        assert result.status == "available"
        assert result.target_kind == (("posterior" if proper else "generalized_posterior") if priors
                                      else ("likelihood" if proper else "robust_score"))
        h = 1e-5
        upper, lower = evaluator([0.25 + h]).log_target, evaluator([0.25 - h]).log_target
        assert upper is not None and lower is not None
        assert result.gradient == pytest.approx([(upper - lower) / (2 * h)], rel=1e-8)


def test_eiv_gradient_whitening_and_failures(evidence: Any) -> None:
    p, coordinates, all_rows = law_rows([150.0, 600.0, 650.0])
    rows, failing = all_rows[:2], all_rows[-1]
    rows[0].observed = 0.125
    u = reg.MeasurementUncertainty()
    u.output_sigma = [0.25, 0.5]
    point = [0.25, 0.125, 0.25]
    u.groups = [reg.measurement_group(p, [0], [reg.measured_input(p, "temperature", sigma=2.0,
                                                                  bounds=(141.0, 610.0), unit="K")])]
    u.correlation = [1.0, 0.25, 0.1, 0.25, 1.0, 0.1, 0.1, 0.1, 1.0]
    signatures = []
    for workers in (1, 2):
        evaluator = reg.log_target_evaluator(p, coordinates, rows, controls=controls(workers=workers), uncertainty=u)
        result = evaluator(point)
        assert result.status == "available"
        assert result.column_roles == [reg.TargetColumnRole.Coordinate, reg.TargetColumnRole.Coordinate,
                                       reg.TargetColumnRole.MeasuredInput]
        assert result.base_gradient == [result.gradient[0], result.gradient[1] / coordinates[1].scale,
                                        result.gradient[2] / 2.0]
        assert result.log_target is not None and result.data_term == result.log_target and result.prior_term == 0.0
        signatures.append(pack("7d", result.log_target, *result.gradient, *result.base_gradient))
    assert signatures[0] == signatures[1]
    h = 1e-5
    finite_differences = []
    for i, derivative in enumerate(result.gradient):
        lo, hi = point.copy(), point.copy()
        lo[i] -= h
        hi[i] += h
        upper, lower = evaluator(hi).log_target, evaluator(lo).log_target
        assert upper is not None and lower is not None
        finite_differences.append((upper - lower) / (2 * h))
        assert derivative == pytest.approx(finite_differences[-1], abs=1e-10, rel=1e-8)
    outside = evaluator([3.0, *point[1:]])
    assert outside.outcome == reg.DesignStatus.OutsideBounds and outside.log_target is None and outside.gradient == []

    candidates = [reg.DesignCandidate(rows[0], measurement_row=0), reg.DesignCandidate(rows[1], measurement_row=1),
                  reg.DesignCandidate(failing)]
    scores = reg.score_design(p, coordinates, rows, point=point, candidates=candidates, controls=controls(), uncertainty=u)
    assert [score.status for score in scores.candidates[:2]] == ["candidate_not_independent"] * 2
    correlation = u.correlation
    u.correlation = None
    independent = reg.score_design(p, coordinates, rows, point=point, candidates=candidates[:2],
                                   controls=controls(), uncertainty=u)
    assert [score.status for score in independent.candidates] == ["candidate_not_independent", "available"]
    u.correlation = correlation
    refused = scores.candidates[-1]
    explicit = reg.score_design(p, coordinates, rows, point=point, candidates=[reg.DesignCandidate(rows[1])],
                                prediction_set=[candidates[-1]], controls=controls(), uncertainty=u, greedy_count=1)
    assert explicit.g is None and explicit.candidates[0].delta_d is not None
    assert explicit.candidates[0].g is None and explicit.greedy[0].g is None and explicit.predictions[0].failure is not None
    assert refused.failure is not None and refused.delta_d is None and refused.g is None and refused.lambda_min is None
    withheld = reg.log_target_evaluator(p, coordinates, [failing], controls=controls())(point[:2])
    assert withheld.failure is not None and withheld.log_target is None and withheld.gradient == []
    assert withheld.status == refused.status == "inadmissible_trial" and withheld.failure.message == refused.failure.message

    # Independent inverse of the declared joint measurement covariance, then Schur complement.
    import numpy as np
    x = log((150.0 + 2.0 * point[2]) / 300.0) / log(2.0)
    unwhitened = np.array([[4.0, 4.0 * x, 8.0 * point[1] / (150.5 * log(2.0))],
                           [2.0, 2.0, 0.0], [0.0, 0.0, 1.0]])
    m = unwhitened.T @ np.linalg.solve(np.array(correlation).reshape((3, 3)), unwhitened)
    reduced = m[:2, :2] - np.outer(m[:2, 2], m[:2, 2]) / m[2, 2]
    assert scores.rank == 2 and scores.lambda_min == pytest.approx(np.linalg.eigvalsh(reduced)[0], rel=1e-13)
    evidence.observe("design-eiv", log_target=result.log_target, gradient=result.gradient,
                     finite_difference=finite_differences, lambda_min=scores.lambda_min, failure=withheld.failure.message)

    with pytest.raises(ParameterError, match="minimax"):
        reg.log_target_evaluator(p, coordinates, rows, controls=controls(), minimax=reg.MinimaxRequest())
    rows[0].kind = reg.ObservationKind.Stability
    with pytest.raises(ParameterError, match="stability"):
        reg.log_target_evaluator(p, coordinates, rows, controls=controls())


def test_straight_line_and_empty_base(evidence: Any) -> None:
    p, coordinates, rows = law_rows([150.0, 300.0, 600.0])
    rows[1].observed = float("nan")
    candidates = [reg.DesignCandidate(row) for row in rows]
    signatures = []
    for workers in (1, 2):
        result = reg.score_design(p, coordinates, [rows[0], rows[2]], point=[0.0, 0.0], candidates=candidates,
                                  prediction_set=candidates, controls=controls(workers=workers), greedy_count=4)
        assert result.status == "available" and result.rank == 2
        assert result.g == pytest.approx(1.0) and result.lambda_min == pytest.approx(2.0)
        assert [score.delta_d for score in result.candidates] == pytest.approx([log(2), log1p(0.5), log(2)])
        assert [score.g for score in result.candidates] == pytest.approx([1.0, 5 / 6, 1.0])
        assert [step.candidate for step in result.greedy] == [0, 2, 0, 2]
        assert [step.log_determinant for step in result.greedy] == pytest.approx([log(8), log(16), log(24), log(36)])
        assert [step.lambda_min for step in result.greedy] == pytest.approx([2, 4, 4, 6])
        assert [step.g for step in result.greedy] == pytest.approx([1, 0.5, 0.5, 1 / 3])
        signatures.append([pack("3d", score.delta_d, score.lambda_min, score.g) for score in result.candidates]
                          + [pack("3d", step.log_determinant, step.lambda_min, step.g) for step in result.greedy])
    assert signatures[0] == signatures[1]
    _, _, inside_rows = law_rows([300 / sqrt(2), 300 * sqrt(2)])
    inside = reg.score_design(p, coordinates, inside_rows, point=[0, 0], candidates=candidates, controls=controls())
    assert inside.g == pytest.approx(2.5)
    empty = reg.score_design(p, coordinates, [], point=[0, 0], candidates=candidates[1:2], controls=controls(), greedy_count=4)
    assert empty.status == empty.candidates[0].status == "singular_base_information" and empty.rank == 0
    assert empty.lambda_min == empty.candidates[0].lambda_min == 0.0
    assert empty.candidates[0].row == [1.0, 0.0] and empty.candidates[0].delta_d is None
    assert empty.g is None and empty.greedy == []
    evidence.observe("design-straight-line", endpoint_g=result.g, interior_g=inside.g,
                     det_gains=[score.delta_d for score in result.candidates],
                     greedy=[step.candidate for step in result.greedy], empty_e=empty.candidates[0].lambda_min)



def test_design_prior_loss_independence_and_prediction_set() -> None:
    p, coordinates, rows = law_rows([150.0, 300.0, 600.0])
    prior = reg.GaussianPrior([1], [0.0], [coordinates[1].scale**2])
    candidates = [reg.DesignCandidate(rows[2])]
    predictions = [reg.DesignCandidate(rows[1])]
    stability_problem = Problem(T=300.0, P=5e6, phases=[Phase("L", kind="liquid")],
                                feed=Amounts({"s0": 0.5, "s1": 0.5}))
    requirement = reg.stability(p, stability_problem, scale=1.0)
    results = [reg.score_design(p, coordinates, [rows[1], requirement], point=[0.5, 0.0], candidates=candidates,
                                prediction_set=predictions, priors=[prior], controls=controls(loss, 0.1))
               for loss in (reg.LossKind.None_, reg.LossKind.Arctan)]
    for result in results:
        score, = result.candidates
        assert result.rank == 2 and result.g == 1.0 and result.lambda_min == 1.0
        assert score.delta_d == pytest.approx(log(3.0))
        assert score.g == pytest.approx(2 / 3)
        assert score.lambda_min == pytest.approx(1.0)
    assert results[0].candidates[0].delta_d == results[1].candidates[0].delta_d

def test_log_linear_design_uses_evaluator_chart(evidence: Any) -> None:
    p = parameters((ETHANE,))
    problem = Problem(T=350.0, P=1e6, phases=[Phase("V", kind="vapor")], feed=Amounts({"s0": 1.0}))
    row = reg.observation(p, "phase_density", problem, phase="V", mass_basis=False, observed=400.0,
                          form="difference", scale=100.0)
    log_row = reg.log_linear([(1, row)], observed=400.0, form="log_ratio")
    coordinate = reg.coordinate(p, [("segment_diameter", "s0", 1.0)], origin=ETHANE[2], scale=0.1)
    v = [0.0]
    differentiated = reg.differentiate(p, [coordinate], observations=[log_row], optimizer=v)
    slope = differentiated.residual_optimizer_gradient[0]
    assert differentiated.optimizer_gradient == [slope] and abs(slope) > 1e-6
    score = reg.score_design(p, [coordinate], [row], point=v, candidates=[reg.DesignCandidate(log_row, 4.0)],
                             controls=controls()).candidates[0]
    assert score.row == [2.0 * slope]
    evidence.observe("design-log-linear", evaluator_slope=slope, candidate_row=score.row)
