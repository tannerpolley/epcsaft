"""Shared-model solves release the GIL across the native binding."""

from concurrent.futures import ThreadPoolExecutor
import struct
import sys
from threading import Barrier, Event

import pytest

from epcsaft import Mixture, Parameters, _core
from epcsaft.equilibrium import Amounts, EquilibriumStart, EquilibriumWorkLimits, Free, Phase, Pinned, Problem
from tests.packets import parameters_json


def test_equilibrium_threads(binary: Mixture) -> None:
    model = binary
    problems = [Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=temperature, P=Free(1.0e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )._native(model) for temperature in (178.0, 179.0, 180.0, 181.0)]
    # Declared starts exercise the optimizer even when the neutral bubble admits the Newton shortcut.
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
            assert state.success and state.requested_tolerance_met and state.linear_solver == "pounce-rs", state.message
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


@pytest.fixture
def binary() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))


def test_shared_compiled_spinodal(binary: Mixture) -> None:
    from epcsaft.equilibrium import SpinodalDeclaration, compile_problem

    declaration = SpinodalDeclaration()
    declaration.density_guess_mol_per_m3 = 4000.0
    declaration.density_nodes = [100.0 * 200.0 ** (k / 1000) for k in range(1001)]
    compiled = compile_problem(binary, Problem(
        T=250.0, P=Free(1e6), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
        phases=[Phase("F", kind="liquid")], spinodal=declaration, row_tolerance=1e-11,
    ))
    ready = Barrier(8)

    def solve(concurrent: bool) -> tuple[int, bytes]:
        if concurrent:
            ready.wait(timeout=15)
        state = compiled.solve()
        assert state.success and state.requested_tolerance_met and state.spinodal is not None, state.message
        values = [state.temperature, state.pressure, *state.coordinates, *state.amounts, *state.mole_fractions,
                  *state.molar_densities, *state.residuals, state.spinodal.search.seed]
        return state.spinodal.search.evaluations, struct.pack(f"{len(values)}d", *values)

    serial = solve(False)
    assert serial[0] > len(declaration.density_nodes)
    with ThreadPoolExecutor(8) as pool:
        workers = [pool.submit(solve, True) for _ in range(8)]
        assert [worker.result(timeout=60) for worker in workers] == [serial] * 8
    print(f"shared compiled spinodal: 8/8 bitwise-identical states, {serial[0]} scan evaluations each")


def test_work_limits_are_snapshotted(binary: Mixture) -> None:
    # At 300 K these starts coalesce, so early success cannot stop the batch.
    problem = Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=300.0, P=Free(1e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )._native(binary)
    count = 64
    starts = [EquilibriumStart()] * count
    limits = EquilibriumWorkLimits(attempts=count, attempt_iterations=1)
    entered, returned = Event(), Event()

    def lower_limit() -> bool:
        assert entered.wait(15)
        limits.attempts = 1
        return not returned.is_set()

    interval = sys.getswitchinterval()
    sys.setswitchinterval(60.0)
    try:
        with ThreadPoolExecutor(1) as pool:
            mutation = pool.submit(lower_limit)
            entered.set()
            try:
                result = _core.solve_equilibrium_starts(binary._model, problem, starts, limits)
            finally:
                returned.set()
            assert mutation.result(timeout=15), "the mutation must occur during the native solve"
    finally:
        sys.setswitchinterval(interval)
    assert len(result.results) == count and all(state is not None and not state.success for state in result.results)
    next_call = _core.solve_equilibrium_starts(binary._model, problem, starts, limits)
    assert next_call.budget_exhausted
    assert next_call.results[0] is not None and next_call.causes[1:] == ["unattempted"] * (count - 1)
    print(f"work-limit snapshot: active call visited {count} starts, next call visited 1")
