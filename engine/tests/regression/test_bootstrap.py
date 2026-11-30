"""Whole-refit workers must preserve the ordered numerical record."""

import os
import struct
from collections.abc import Sequence

from epcsaft import Mixture, regression
from tests.native_inputs import ETHANE, parameters


def test_bootstrap_worker_count() -> None:
    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    truth = Mixture(parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), .018)]))
    x = {"s0": .5, "s1": .5}
    rows = [
        regression.density(p, t, truth.state(t, rho=180.0, x=x).pressure, x,
                           phase="vapor", observed=180.0, form="difference",
                           scale=180.0, mass_basis=False)
        for t in (270.0, 280.0, 290.0, 300.0)
    ]
    coordinates = [regression.coordinate(p, [("k_ij", ("s0", "s1"), 1.)],
                                         origin=0., scale=.01, bounds=(-.1, .1))]
    groups = [0, 1, 2, 3]
    starts = [[-3.0], [4.0]]
    draws = regression.bootstrap_multiplicities(4, 8, 356)

    def controls(workers: int) -> regression.FitControls:
        return regression.FitControls(maximum_iterations=100, maximum_elapsed_time_seconds=600., workers=workers)

    base = regression.fit(p, coordinates, rows, controls=controls(1))
    assert base.usable and base.status == "converged", base.message

    def run(workers: int) -> regression.BootstrapResult:
        return regression.fit(p, coordinates, rows, controls=controls(workers), groups=groups,
                              starts=starts, bootstrap=(base, draws, [0.5]), prediction_rows=[rows[0]])

    one, three = run(1), run(3)
    for count, result in ((1, one), (3, three)):
        pids = {draw.process_id for draw in result.records}
        assert len(pids) == count and 0 not in pids and os.getpid() not in pids, pids
        assert len(result.records) == len(draws)
        assert result.missing == 0, [(draw.status, draw.message) for draw in result.records]
        assert all(start.message != "time limit reached" for draw in result.records for start in draw.starts)
        print(f"{count} workers: {sorted(pids)}, {len(result.records)} draws, selection counts {result.selected_counts}")

    def scientific_record(draw: regression.BootstrapRecord) -> tuple[object, ...]:
        def bits(values: Sequence[float]) -> bytes:
            return struct.pack(f"{len(values)}d", *values)

        assert len(draw.predictions) == 1 and draw.predictions[0].value is not None
        prediction = draw.predictions[0]
        value = prediction.value
        assert value is not None
        return (
            draw.index, draw.multiplicities, draw.status, draw.selected_start,
            [(s.status, s.termination, bits([s.cost]), bits(s.optimizer), bits(s.physical),
              s.active_lower, s.active_upper, s.rank, s.iterations, s.residual_evaluations,
              s.jacobian_evaluations) for s in draw.starts],
            prediction.observation_status, bits([value]),
        )

    for index, (a, b) in enumerate(zip(one.records, three.records, strict=True)):
        assert a.index == index and a.multiplicities == draws[index]
        assert scientific_record(a) == scientific_record(b)
