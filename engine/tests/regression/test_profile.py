"""Public transport and falsifiers for the native profile scan."""
from math import sqrt
from struct import pack
from sys import float_info
from typing import Any

import pytest

from epcsaft import ParameterError, Parameters, regression as reg
from epcsaft.equilibrium import Amounts, EOS_STANDARD_STATE_ID, Phase, Problem, Reaction, ReactionLogPolynomial
from tests.native_inputs import ETHANE, parameters
from tests.regression.test_loss_prior import constant_rows, controls

CHI95 = 3.841459


def reciprocal_law() -> tuple[Parameters, list[reg.Coordinate], list[reg.Observation], list[float]]:
    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    law = ReactionLogPolynomial(0.25, -30.0, 0.0, 0.0, 300.0, 250.0, 450.0, EOS_STANDARD_STATE_ID)
    reaction = Reaction({"s0": -1.0, "s1": 1.0}, name="law", correlation=law)
    rows = []
    temperatures = [250.0, 250.0, 300.0, 300.0, 375.0, 375.0]
    for i, t in enumerate(temperatures):
        problem = Problem(T=t, P=5e6, phases=[Phase("L", kind="liquid")],
                          feed=Amounts({"s0": 0.5, "s1": 0.5}), reactions=[reaction])
        row = reg.observation(p, "pressure", problem, observed=law.a + law.b / t + (-0.01, 0.01)[i % 2],
                              form="difference", scale=0.2, mass_basis=False)
        row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
        rows.append(row)
    coordinates = [
        reg.reaction_coordinate("law", "a", origin=0.0, scale=1.0, bounds=(-20.0, 20.0)),
        reg.reaction_coordinate("law", "b", origin=0.0, scale=300.0),
    ]
    return p, coordinates, rows, temperatures


def test_linear_profile_worker_identity_and_interpolation(evidence: Any) -> None:
    p, coordinates, rows, temperatures = reciprocal_law()
    sx, sxx = sum(1 / t for t in temperatures), sum(1 / t**2 for t in temperatures)
    caa = 0.2**2 * sxx / (len(rows) * sxx - sx**2)
    a, b, sd = 0.25, -30.0, sqrt(caa)
    grid = [a + 3 * sd, a - sd, a, a - 3 * sd, a + sd]
    profiles = []
    for workers in (1, 2):
        fit_controls = controls(workers=workers)
        base = reg.fit(p, coordinates, rows, controls=fit_controls)
        assert base.usable and base.status == "converged"
        scan = reg.profile_likelihood(p, coordinates, rows, base=base, coordinate=0, grid=grid,
                                      thresholds=[CHI95], noise_scale="known", controls=fit_controls, seconds=30.0)
        assert scan.profile_kind == "likelihood" and scan.chi_square_calibrated
        assert not scan.lower_minimum_found and not scan.time_limit_reached
        assert scan.largest_delta == pytest.approx(9.0, rel=1e-10)
        assert [point.q_k for point in scan.points] == grid
        signature = []
        for point in scan.points:
            assert point.status == "converged" and point.usable and not point.stability_penalty_active
            assert point.F_PL is not None and point.delta is not None and point.delta_scaled is not None
            assert point.delta == pytest.approx((point.q_k - a)**2 / caa, abs=1e-10 * max(1.0, point.F_PL))
            resolution = 0.2 * sqrt(32 * float_info.epsilon * point.F_PL / sxx)
            assert point.physical[1] == pytest.approx(b - sx / sxx * (point.q_k - a), abs=resolution)
            numeric = [point.q_k, point.F_PL, point.delta, point.delta_scaled, point.stability_cost,
                       *point.optimizer, *point.physical]
            signature.append((pack(f"{len(numeric)}d", *numeric), point.status, point.termination, point.usable,
                              point.stability_penalty_active, point.iterations, point.trial_failures))
        interval, = scan.intervals
        limits = []
        for sign, limit in [(-1, interval.lower), (1, interval.upper)]:
            assert limit.status == "crossed" and limit.bracket is not None and limit.interpolated is not None
            inside, outside = (sign * (value - a) for value in limit.bracket)
            assert inside < 1.959964 * sd < outside
            assert limit.interpolated == pytest.approx(a + sign * sd * (1 + (CHI95 - 1) / 4), rel=1e-10)
            limits.append(pack("3d", *limit.bracket, limit.interpolated))
        profiles.append((signature, limits, pack("2d", scan.base_q, scan.largest_delta)))
    assert profiles[0] == profiles[1]
    evidence.observe("profile-linear", caa=caa, estimates=[a, b], delta=[point.delta for point in scan.points],
                     bracket=[interval.lower.bracket, interval.upper.bracket], workers=[1, 2])

    budgets = [100, 1, 100, 100, 100]
    gapped = reg.profile_likelihood(p, coordinates, rows, base=base, coordinate=0, grid=grid, thresholds=[CHI95],
                                    noise_scale="estimated", controls=fit_controls, seconds=30.0, point_iterations=budgets)
    assert not gapped.chi_square_calibrated and gapped.profile_kind == "objective"
    assert gapped.points[1].iterations == 1 and gapped.points[1].F_PL is not None and gapped.points[1].delta is None
    assert gapped.points[3].delta is not None
    assert gapped.intervals[0].lower.status == "unresolved" and gapped.intervals[0].lower.interpolated is None
    assert gapped.intervals[0].upper.status == "crossed"


@pytest.mark.parametrize(("loss", "scale", "kind"), [
    (reg.LossKind.Huber, 1.0, "non_gaussian_likelihood"),
    (reg.LossKind.SoftLOne, 1.0, "non_gaussian_likelihood"),
    (reg.LossKind.Cauchy, 1.25, "non_gaussian_likelihood"),
    (reg.LossKind.Cauchy, 1.0, "robust_score"),
    (reg.LossKind.Cauchy, 0.9, "robust_score"),
    (reg.LossKind.Arctan, 1.0, "robust_score"),
])
def test_profile_kinds_and_prior_precedence(loss: reg.LossKind, scale: float, kind: str) -> None:
    p, coordinate, rows = constant_rows([-0.2, 0.2])
    fit_controls = controls(loss, scale)
    for priors, expected in [((), kind), ((reg.GaussianPrior([0], [0.0], [1.0]),), "penalized")]:
        base = reg.fit(p, [coordinate], rows, controls=fit_controls, priors=priors)
        scan = reg.profile_likelihood(p, [coordinate], rows, base=base, coordinate=0,
                                      grid=[-0.5, 0.5], thresholds=[CHI95], noise_scale="known",
                                      controls=fit_controls, seconds=30.0, priors=priors)
        assert scan.profile_kind == expected and not scan.chi_square_calibrated


def test_flat_profile_and_bad_requests() -> None:
    p = parameters((ETHANE,) * 3, pairs=[("k_ij", (0, 1), 0.0), ("k_ij", (0, 2), 0.0), ("k_ij", (1, 2), 0.0)])
    problem = Problem(T=300.0, P=5e6, phases=[Phase("L", kind="liquid")],
                      feed=Amounts({"s0": 0.3, "s1": 0.3, "s2": 0.4}), reactions=[
                          Reaction({"s0": -1.0, "s1": 1.0}, name="law", equilibrium_constant=1.0),
                          Reaction({"s1": -1.0, "s2": 1.0}, name="other", equilibrium_constant=1.0),
                      ])
    rows = [reg.observation(p, "pressure", problem, observed=y, form="difference", scale=1.0, mass_basis=False)
            for y in (-0.2, 0.2)]
    for row in rows:
        row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
    coordinate = reg.reaction_coordinate("law", "a", origin=0.0, scale=1.0, bounds=(-20.0, 20.0))
    axis = reg.reaction_log_shift({"law": 1.0, "other": 1.0}, origin=0.0, scale=1.0, bounds=(-1.0, 1.0))
    coordinates = [coordinate, axis]
    fit_controls = controls()
    base = reg.fit(p, coordinates, rows, controls=fit_controls)

    def scan(**overrides: Any) -> reg.ProfileResult:
        declarations: dict[str, Any] = dict(base=base, coordinate=1, grid=[-1.0, 0.5], thresholds=[CHI95],
                            noise_scale="known", controls=fit_controls, seconds=30.0)
        return reg.profile_likelihood(p, coordinates, rows, **(declarations | overrides))

    profile = scan()
    assert base.covariance.data_rank == 1 and not profile.chi_square_calibrated
    assert [point.delta for point in profile.points] == pytest.approx([0.0, 0.0], abs=1e-10)
    assert [point.physical[1] for point in profile.points] == [-1.0, 0.5]
    assert profile.intervals[0].lower.status == "open_at_bound"
    assert profile.intervals[0].upper.status == "open_at_grid_end"
    refusals: list[tuple[dict[str, Any], str]] = [
        (dict(grid=[]), "grid"), (dict(grid=[-1.1]), "bounds"),
        (dict(grid=[float("nan")]), "finite"), (dict(grid=[0.5, 0.5]), "distinct"),
        (dict(thresholds=[0]), "thresholds"), (dict(coordinate=2), "dependent holds"),
        (dict(minimax=reg.MinimaxRequest()), "minimax"), (dict(noise_scale="relative"), "noise_scale"),
        (dict(base=reg.fit(p, coordinates, [], controls=fit_controls)), "usable converged"),
    ]
    for changes, message in refusals:
        with pytest.raises(ParameterError, match=message):
            scan(**changes)
    invalid_start, = reg.fit(p, coordinates, rows, starts=[[0.0, 0.0, 0.0]], controls=fit_controls)
    assert invalid_start.status == "invalid_setup" and "fit start width" in invalid_start.message
    with pytest.raises(TypeError, match="noise_scale"):
        reg.profile_likelihood(p, coordinates, rows, base=base, coordinate=0, grid=[0.5],
                               thresholds=[CHI95], controls=fit_controls, seconds=30.0)  # type: ignore[call-arg]


def test_measured_temperature_is_a_nuisance_column() -> None:
    p, _, rows = constant_rows([1.52, 1.59, 1.72])
    temperatures = [300.0, 320.0, 340.0]
    observations = []
    uncertainty = reg.MeasurementUncertainty()
    for t, value in zip(temperatures, [1.52, 1.59, 1.72], strict=True):
        reaction = Reaction({"s0": -1.0, "s1": 1.0}, name="law",
                            correlation=ReactionLogPolynomial(0.0, 0.0, 0.0, 0.0045, 300.0, 250.0, 450.0,
                                                              EOS_STANDARD_STATE_ID))
        problem = Problem(T=t, P=5e6, phases=[Phase("L", kind="liquid")], reactions=[reaction],
                          feed=Amounts({"s0": 0.5, "s1": 0.5}))
        row = reg.observation(p, "pressure", problem, observed=value, form="difference", scale=1.0, mass_basis=False)
        row.kind, row.reaction = reg.ObservationKind.LogEquilibriumConstant, "law"
        observations.append(row)
    uncertainty.groups = [reg.measurement_group(p, [i], [reg.measured_input(p, "temperature", sigma=2.0,
                          bounds=(250.0, 450.0), unit="K")]) for i in range(len(rows))]
    uncertainty.output_sigma = [0.02] * len(rows)
    coordinates = [reg.reaction_coordinate("law", "d", origin=0.0, scale=0.001, bounds=(0.001, 0.01))]
    fit_controls = controls()
    base = reg.fit(p, coordinates, observations, controls=fit_controls, uncertainty=uncertainty)
    slope = 0.005
    scan = reg.profile_likelihood(p, coordinates, observations, base=base, coordinate=0, grid=[slope],
                                  thresholds=[CHI95], noise_scale="known", controls=fit_controls,
                                  uncertainty=uncertainty, seconds=30.0)
    assert scan.chi_square_calibrated and base.covariance.data_rank == 4
    point, = scan.points
    # Minimize [(d T - y)/0.02]^2 + [(T - T_measured)/2]^2 at fixed d.
    expected = [2 * slope * (y - slope * t) / (0.02**2 + (2 * slope)**2)
                for t, y in zip(temperatures, [1.52, 1.59, 1.72], strict=True)]
    assert point.optimizer[1:] == pytest.approx(expected, abs=1e-10)
    with pytest.raises(ParameterError, match="measured inputs"):
        reg.profile_likelihood(p, coordinates, observations, base=base, coordinate=1, grid=[0],
                               thresholds=[CHI95], noise_scale="known", controls=fit_controls,
                               uncertainty=uncertainty, seconds=30.0)
