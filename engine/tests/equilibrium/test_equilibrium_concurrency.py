"""Shared-model Ipopt solves release the GIL across the native binding."""

from concurrent.futures import ThreadPoolExecutor
import struct
import sys
from threading import Barrier, Event

import pytest

from epcsaft import Mixture, Parameters, _core
from epcsaft.equilibrium import Amounts, EquilibriumStart, EquilibriumWorkLimits, Free, Phase, Pinned, Problem
from tests.packets import parameters_json


def test_equilibrium_threads(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE", raising=False)
    monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "dense")
    model = Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))
    problems = [Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=temperature, P=Free(1.0e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )._native(model) for temperature in (178.0, 179.0, 180.0, 181.0)]
    # Declared starts force Ipopt even when the neutral bubble admits the Newton shortcut.
    starts = [EquilibriumStart()]
    limits = EquilibriumWorkLimits()
    entered, returned = Event(), Event()
    ready = Barrier(len(problems))

    def solve(index: int, concurrent: bool) -> list[bytes]:
        observe = concurrent and index == 0
        if concurrent:
            ready.wait(timeout=15)
        if observe:
            entered.set()
        try:
            batches = [_core.solve_equilibrium_starts(model._model, problems[index], starts, limits) for _ in range(16)]
        finally:
            if observe:
                returned.set()
        snapshots = []
        for batch in batches:
            state, = batch.results
            assert state is not None, batch.causes
            assert state.success and state.requested_tolerance_met and state.linear_solver == "dense", state.message
            assert state.pressure is not None
            values = [state.pressure, *state.mole_fractions, *state.molar_densities, *state.amounts]
            snapshots.append(struct.pack(f"{len(values)}d", *values))
        return snapshots

    def python_made_progress() -> bool:
        return entered.wait(timeout=15) and not returned.is_set()

    serial = [solve(i, False) for i in range(len(problems))]
    interval = sys.getswitchinterval()
    # Exclude normal interpreter time slicing during the observed sequence.
    sys.setswitchinterval(60.0)
    try:
        with ThreadPoolExecutor(len(problems) + 1) as pool:
            observer = pool.submit(python_made_progress)
            workers = [pool.submit(solve, i, True) for i in range(len(problems))]
            assert [worker.result(timeout=30) for worker in workers] == serial
            assert observer.result(timeout=15), "Python could not run during the native solve"
    finally:
        sys.setswitchinterval(interval)
