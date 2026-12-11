"""Shared-model Ipopt solves release the GIL across the native binding."""

from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor, wait
from contextlib import contextmanager
from ctypes import CDLL
from pathlib import Path
import struct
import sys
from threading import Barrier, Event

import pytest

from epcsaft import Mixture, Parameters, _core, trace
from epcsaft.equilibrium import Amounts, EquilibriumStart, EquilibriumWorkLimits, Free, Phase, Pinned, Problem
from tests.packets import parameters_json


def test_equilibrium_threads(binary: Mixture, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE", raising=False)
    monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "dense")
    model = binary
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


@pytest.fixture
def binary() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))


def test_shared_compiled_spinodal(binary: Mixture, monkeypatch: pytest.MonkeyPatch) -> None:
    from epcsaft.equilibrium import SpinodalDeclaration, compile_problem

    monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE", raising=False)
    monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "dense")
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


def test_work_limits_are_snapshotted(binary: Mixture, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # The missing custom solver refuses each attempt, so early success cannot stop the batch.
    options = tmp_path / "refuse.opt"
    options.write_text("linear_solver custom\n", encoding="utf-8")
    monkeypatch.setenv("EPCSAFT_IPOPT_OPTIONS_FILE", str(options))
    problem = Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=180.0, P=Free(1e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )._native(binary)
    count = 64
    starts = [EquilibriumStart()] * count
    limits = EquilibriumWorkLimits(attempts=count)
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
    assert sum(cause != "unattempted" for cause in result.causes) == count
    next_call = _core.solve_equilibrium_starts(binary._model, problem, starts, limits)
    assert next_call.budget_exhausted
    assert sum(cause != "unattempted" for cause in next_call.causes) == 1
    print(f"work-limit snapshot: active call visited {count} starts, next call visited 1")


@contextmanager
def hold_sparse_ipopt() -> Iterator[None]:
    stem = Path(_core.__file__).resolve().parent
    owner = next(
        path for path in stem.glob("*epcsaft_ipopt_lock.*") if path.suffix in {".so", ".dylib", ".dll"}
    )
    guard = CDLL(str(owner))
    for function in (guard.epcsaft_sparse_ipopt_lock, guard.epcsaft_sparse_ipopt_unlock):
        function.argtypes = []
        function.restype = None
    guard.epcsaft_sparse_ipopt_lock()
    try:
        yield
    finally:
        guard.epcsaft_sparse_ipopt_unlock()


@pytest.mark.parametrize("from_file", [False, True], ids=["trace", "options-file"])
def test_sparse_initialize_preserves_log_until_lock_acquired(
    binary: Mixture, monkeypatch: pytest.MonkeyPatch, tmp_path: Path, from_file: bool,
) -> None:
    trace_log = tmp_path / "trace.log"
    log = trace_log
    monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE", raising=False)
    monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "mumps")
    if from_file:
        # The options file takes precedence over the dense override and the trace destination.
        log = tmp_path / "ipopt.log"
        options = tmp_path / "ipopt.opt"
        options.write_text(f'linear_solver mumps\noutput_file "{log}"\nfile_print_level 5\n', encoding="utf-8")
        monkeypatch.setenv("EPCSAFT_IPOPT_OPTIONS_FILE", str(options))
        monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "dense")
    sentinel = "previous journal contents\n"
    if from_file:
        log.write_text(sentinel, encoding="utf-8")
    trace_log.write_text(sentinel, encoding="utf-8")
    problem = Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=180.0, P=Free(1e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )._native(binary)
    entered = Event()

    def solve() -> _core.EquilibriumStartsResult:
        with trace(ipopt_log=str(trace_log), ipopt_print_level=5):
            entered.set()
            result = _core.solve_equilibrium_starts(binary._model, problem, [EquilibriumStart()], EquilibriumWorkLimits())
        return result

    with ThreadPoolExecutor(1) as pool:
        with hold_sparse_ipopt():
            worker = pool.submit(solve)
            assert entered.wait(15)
            assert not wait([worker], timeout=0.3).done
            waiting_trace = trace_log.read_text(encoding="utf-8")
            if from_file:
                assert log.read_text(encoding="utf-8") == sentinel
            if not from_file:
                # The waiting attempt has selected MUMPS. A new attempt should select dense.
                monkeypatch.setenv("EPCSAFT_IPOPT_LINEAR_SOLVER", "dense")
        result, = worker.result(timeout=15).results
    assert result is not None and result.success
    assert (waiting_trace, result.linear_solver) == (sentinel, "mumps")
    text = log.read_text(encoding="utf-8")
    assert "EXIT: Optimal Solution Found." in text and sentinel not in text
    print("sparse Initialize: journal contents preserved while blocked, complete solve log after release")
    if from_file:
        assert trace_log.read_text(encoding="utf-8") == sentinel
        monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE")
    with ThreadPoolExecutor(1) as pool:
        with hold_sparse_ipopt():
            dense, = pool.submit(solve).result(timeout=15).results
    assert dense is not None and dense.success and dense.linear_solver == "dense"
    print("dense solved while the sparse guard was held by another thread")
