"""Public Pareto sweeps on measured source-law intercepts."""
from struct import pack
from typing import Any

import pytest

from epcsaft import ParameterError, regression as reg
from tests.regression.test_loss_prior import constant_rows, controls


def sweep(values: list[float], **overrides: Any) -> reg.ParetoResult:
    p, coordinate, rows = constant_rows(values)
    options: dict[str, Any] = dict(objectives=[[0], [1]], method=reg.EpsilonConstraint(0, [0.25, 0.5]),
                                   controls=controls(), tolerance=1e-7, shared_iterations=200, shared_seconds=30.0)
    return reg.pareto(p, [coordinate], rows, **(options | overrides))


@pytest.mark.parametrize("method", [reg.EpsilonConstraint(1, [0.25, 0.5625]),
                                    reg.AugmentedChebyshev([[1.0, 1.0], [1.0, 9.0]], 0.1)])
def test_payoff_and_worker_identity(method: reg.EpsilonConstraint | reg.AugmentedChebyshev, evidence: Any) -> None:
    # The first group has mean 1 and irreducible cost 2. The second has mean 3.
    signatures = []
    for workers in (1, 2):
        result = sweep([0.0, 2.0, 3.0, 42.0], objectives=[[0, 1], [2]], weights=[2.0, 2.0, 1.0, 0.0],
                       method=method, controls=controls(workers=workers))
        assert result.stop == "none"
        # The first cost rounds to its minimum before a is exactly 1. Check the cross-cost at the returned a.
        parameters, coordinate, rows = constant_rows([0.0, 2.0, 3.0, 42.0])
        second = reg.log_target_evaluator(parameters, [coordinate], rows, controls=controls(),
                                          weights=[0.0, 0.0, 1.0, 0.0])(result.anchors[0].optimizer)
        assert second.log_target is not None
        assert result.payoff[0] == pytest.approx([2.0, -second.log_target], rel=1e-10)
        assert result.payoff[1] == pytest.approx([10.0, 0.0], rel=1e-10, abs=1e-12)
        assert result.ideal_estimate == pytest.approx([2.0, 0.0], abs=1e-12)
        assert result.nadir_estimate == pytest.approx([10.0, -second.log_target], rel=1e-10)
        assert result.scales == pytest.approx([8.0, -second.log_target], rel=1e-10)
        signature: list[tuple[Any, ...]] = []
        for anchor, row in zip(result.anchors, result.payoff, strict=True):
            assert anchor.usable and anchor.status == "converged"
            signature.append((anchor.termination, pack("4d", *anchor.optimizer, *anchor.physical, *row)))
        for point, a, f, normalized in zip(result.points, [2.0, 2.5], [[4.0, 0.5], [6.5, 0.125]],
                                           [[0.25, 0.25], [0.5625, 0.0625]], strict=True):
            assert point.status == "solved" and point.usable and point.nondominated
            assert point.physical == pytest.approx([a], abs=1e-7)
            assert point.f == pytest.approx(f, abs=8e-7)
            assert point.normalized == pytest.approx(normalized, abs=1e-7)
            signature.append((point.status, point.solver_status, point.application_status, point.duplicate_of,
                              pack("10d", *point.optimizer, *point.physical, *point.f, *point.normalized,
                                   point.primal, point.stationarity, point.dual_sign, point.complementarity)))
        signatures.append(signature)
        evidence.observe("pareto-weighted", workers=workers, payoff=result.payoff,
                         physical=[p.physical for p in result.points], costs=[p.f for p in result.points])
    assert signatures[0] == signatures[1]


def test_refusals_and_stops() -> None:
    flat = sweep([0.0, 0.0])
    assert flat.stop == "no_tradeoff" and flat.no_tradeoff == [0, 1]
    assert flat.payoff == [[0.0, 0.0], [0.0, 0.0]]
    assert all(p.status == "not_run" for p in flat.points)
    limited = sweep([0.0, 1.0], shared_iterations=1)
    first, second = limited.points
    assert limited.stop == "iterations" and first.status == "stopped"
    assert first.f and first.normalized and first.physical and first.solver_status
    assert not first.usable and not first.nondominated and second.status == "not_run"
    assert sweep([0.0, 1.0], shared_seconds=1e-15).stop == "time"
    low = reg.FitControls(maximum_iterations=1, maximum_elapsed_time_seconds=30.0)
    failed = sweep([0.0, 1.0], controls=low)
    assert failed.stop == "anchor_failure" and len(failed.anchors) == 2
    assert failed.anchors[1].status == "limit_reached" and failed.payoff[0]
    assert not failed.scales

    refusals: list[tuple[dict[str, Any], str]] = [
        (dict(objectives=[[0]]), "at least two"), (dict(objectives=[[0], []]), "empty"),
        (dict(objectives=[[0], [0, 1]]), "overlapping"), (dict(weights=[0.0, 1.0]), "positive-weight"),
        (dict(method=reg.EpsilonConstraint(2, [0.5])), "primary"),
        (dict(method=reg.EpsilonConstraint(0, [1.0])), "levels"),
        (dict(method=reg.AugmentedChebyshev([[0.0, 1.0]], 0.1)), "positive weight"),
        (dict(method=reg.AugmentedChebyshev([[1.0, 1.0]], -0.1)), "augmentation"),
        (dict(controls=controls(reg.LossKind.Huber)), "robust"),
        (dict(priors=[reg.GaussianPrior([0], [0.0], [1.0])]), "priors"),
        (dict(uncertainty=reg.MeasurementUncertainty()), "uncertainty"),
        (dict(minimax=reg.MinimaxRequest()), "minimax"), (dict(tolerance=0.0), "tolerance"),
    ]
    for options, cause in refusals:
        with pytest.raises(ParameterError, match=cause):
            sweep([0.0, 1.0], **options)
    p, coordinate, rows = constant_rows([0.0, 1.0])
    rows[1].kind = reg.ObservationKind.Stability
    with pytest.raises(ParameterError, match="stability"):
        reg.pareto(p, [coordinate], rows, objectives=[[0], [1]], method=reg.EpsilonConstraint(0, [0.25]),
                   controls=controls(), tolerance=1e-7, shared_iterations=100, shared_seconds=30.0)
