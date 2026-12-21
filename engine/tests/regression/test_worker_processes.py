"""Threaded fits preserve ordered results and join workers on interruption."""

import ctypes
import json
import os
from pathlib import Path
import signal
import struct
import subprocess
import sys
import time
from typing import Any

import pytest


def fit(workers: int, count: int = 12, failure: bool = False) -> Any:
    from epcsaft import Mixture, regression as reg
    from tests.native_inputs import ETHANE, parameters

    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    model = Mixture(p)
    rows = [reg.density(p, t, model.state(t, rho=100.0, x={"s0": 0.5, "s1": 0.5}).pressure,
                       {"s0": 0.5, "s1": 0.5}, phase="vapor", observed=101.0,
                       form="difference", scale=100.0, mass_basis=False) for t in (300. + .04 * i for i in range(count))]
    if failure:
        for row in rows[1:]:
            row.observed, row.scale = 1e300, 1e-300
    coordinate = reg.coordinate(p, [("k_ij", ("s0", "s1"), 1.)], origin=0., scale=.01, bounds=(-.1, .1))
    return reg.fit(p, [coordinate], rows, controls=reg.FitControls(
        maximum_iterations=20, maximum_elapsed_time_seconds=30., workers=workers))


def record(result: Any) -> dict[str, Any]:
    out = {name: getattr(result, name) for name in (
        "optimizer", "physical", "residuals", "optimizer_jacobian", "predictions", "status",
        "residual_evaluations", "jacobian_evaluations", "iterations")}
    out["failures"] = [(f.observation, f.status.name, f.jacobian, f.message) for f in result.failures]
    convergence = result.first_numerical_failure
    out["first_numerical_failure"] = None if convergence is None else {
        key: (struct.pack('d', value).hex() if isinstance(value := getattr(convergence, key), float) else value) for key in ('residual', 'floor', 'amplification', 'contraction', 'iterations', 'evaluations')}
    return out


@pytest.mark.parametrize("failure", [False, True])
def test_worker_numerical_agreement(failure: bool) -> None:
    a = record(fit(1, failure=failure))
    for workers in (2, 4, 8):
        b = record(fit(workers, failure=failure))
        print("serial", json.dumps(a), "parallel", json.dumps(b), flush=True)
        assert a["status"] == b["status"], b["failures"]
        assert a == b
        for name in ("optimizer", "physical", "residuals", "optimizer_jacobian", "predictions"):
            assert struct.pack(f"{len(a[name])}d", *a[name]) == struct.pack(f"{len(b[name])}d", *b[name])
    if failure:
        assert a["failures"][0][0] == 1
    else:
        assert a["status"] == "converged"


def _check_workers_with_concurrent_states() -> None:
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier, Event

    from epcsaft import Pure
    from tests.native_inputs import ETHANE, parameters

    model = Pure(parameters((ETHANE,)))
    # Keep the same 255 property callers alive while the fit workers run.
    # Each caller evaluates a distinct state before waiting.
    ready, release = Barrier(256, timeout=30), Event()

    def hold_state(i: int) -> None:
        try:
            model.state(300.0 + i, rho=100.0).pressure
            ready.wait()
            release.wait()
        except BaseException:
            ready.abort()
            raise

    with ThreadPoolExecutor(255) as pool:
        holders = [pool.submit(hold_state, i) for i in range(255)]
        try:
            ready.wait()
            test_worker_numerical_agreement(False)
        finally:
            release.set()
            for holder in holders:
                holder.result()


def test_workers_with_concurrent_states() -> None:
    command = ("from tests.regression.test_worker_processes import _check_workers_with_concurrent_states;"
               " _check_workers_with_concurrent_states()")
    process = subprocess.run([sys.executable, "-c", command], capture_output=True, text=True, timeout=60,
                             cwd=Path(__file__).resolve().parents[2])
    assert process.returncode == 0, process.stderr


def thread_count(pid: int) -> int:
    if sys.platform == "darwin":
        result = subprocess.run(["ps", "-M", "-p", str(pid)], capture_output=True, text=True, check=True)
        return len(result.stdout.splitlines()) - 1
    if sys.platform != "win32":
        return len(list(Path(f"/proc/{pid}/task").iterdir()))

    from ctypes import wintypes as w

    class Entry(ctypes.Structure):
        _fields_ = [("size", w.DWORD), ("usage", w.DWORD), ("tid", w.DWORD), ("owner", w.DWORD),
                    ("base_priority", w.LONG), ("delta_priority", w.LONG), ("flags", w.DWORD)]

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.CreateToolhelp32Snapshot.restype = w.HANDLE
    kernel.Thread32First.argtypes = [w.HANDLE, ctypes.POINTER(Entry)]
    kernel.Thread32Next.argtypes = [w.HANDLE, ctypes.POINTER(Entry)]
    kernel.CloseHandle.argtypes = [w.HANDLE]
    snapshot = kernel.CreateToolhelp32Snapshot(4, 0)  # TH32CS_SNAPTHREAD
    assert snapshot != w.HANDLE(-1).value
    entry = Entry()
    entry.size = ctypes.sizeof(entry)
    count = 0
    try:
        ok = kernel.Thread32First(snapshot, ctypes.byref(entry))
        while ok:
            count += entry.owner == pid
            ok = kernel.Thread32Next(snapshot, ctypes.byref(entry))
    finally:
        kernel.CloseHandle(snapshot)
    return count


def _candidate_fit(count: int) -> Any:
    from epcsaft import regression as reg
    from tests.regression.test_loss_prior import constant_rows, controls

    p, coordinate, rows = constant_rows([1.0])
    search = reg.GlobalFitControls(reg.GlobalSampler.Sobol, count, 42, None, 2, 0.0, count + 1, 100, 30.0)
    return reg.global_fit(p, [coordinate], rows, controls=search, fit_controls=controls(workers=8)).best


def _cleanup_host(candidates: bool) -> None:
    signal.signal(getattr(signal, "SIGBREAK", signal.SIGINT), signal.default_int_handler)
    fit(1)  # Warm imports and numerical pools on the caller without spawning transient fit threads.
    before = thread_count(os.getpid())
    print(f"ready {before}", flush=True)
    try:
        while True:
            if candidates:
                _candidate_fit(10000)
            else:
                fit(8, 1000)
    except KeyboardInterrupt:
        # On Linux, /proc/<pid>/task reaping can briefly lag pthread_join() completion.
        deadline = time.monotonic() + 2.0
        while thread_count(os.getpid()) > before and time.monotonic() < deadline:
            time.sleep(0.005)
        print(json.dumps(["KeyboardInterrupt", thread_count(os.getpid())]), flush=True)
        sys.stdin.readline()  # The supervisor inspects the thread count while the host stays alive.
        subsequent = _candidate_fit(8) if candidates else fit(8)
        assert subsequent.usable and subsequent.status == "converged", subsequent.message
        print("refit converged", flush=True)


@pytest.mark.parametrize("candidates", [False, True])
def test_worker_cancellation(candidates: bool) -> None:
    from concurrent.futures import ThreadPoolExecutor

    command = f"from tests.regression.test_worker_processes import _cleanup_host; _cleanup_host({candidates})"
    flags = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP") if sys.platform == "win32" else 0
    process = subprocess.Popen([sys.executable, "-c", command], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True, creationflags=flags,
                               cwd=Path(__file__).resolve().parents[2])
    assert process.stdin and process.stdout
    stream = process.stdout

    def ready() -> int:
        for line in stream:
            if line.startswith("ready "):
                return int(line.split()[1])
        pytest.fail("fit host exited during warmup")

    readers = ThreadPoolExecutor(1)
    try:
        before = readers.submit(ready).result(timeout=30)
        deadline = time.monotonic() + 30
        while time.monotonic() < deadline and process.poll() is None:
            if thread_count(process.pid) > before:
                break
            time.sleep(.001)
        else:
            pytest.fail("fit never started native threads")
        process.send_signal(getattr(signal, "CTRL_BREAK_EVENT") if sys.platform == "win32" else signal.SIGINT)
        report = readers.submit(process.stdout.readline).result(timeout=30)
        assert json.loads(report) == ["KeyboardInterrupt", before]
        assert thread_count(process.pid) == before
        process.stdin.write("observed\n")
        process.stdin.flush()
        stdout, stderr = process.communicate(timeout=30)
        assert process.returncode == 0, stderr
        assert stdout.strip() == "refit converged"
    finally:
        if process.poll() is None:
            process.kill()
        process.communicate(timeout=30)
        readers.shutdown(wait=True)


@pytest.mark.parametrize("failure", [False, True])
def test_reactive_solvent_worker_agreement(failure: bool) -> None:
    from epcsaft import Mixture, regression as reg
    from epcsaft.equilibrium import Amounts, Phase, Problem, Reaction
    from tests.native_inputs import ETHANE, parameters

    p = parameters((ETHANE,) * 2, pairs=[("k_ij", (0, 1), 0.0)])
    model = Mixture(p)
    rows = []
    for temperature in (180.0, 185.0):
        problem = Problem(phases=[Phase("L", kind="liquid")], T=temperature, P=1e5,
                          feed=Amounts({"s0": 0.5, "s1": 0.5}),
                          reactions=[Reaction({"s0": -1, "s1": 1}, equilibrium_constant=2.0)])
        row = reg.observation(p, "solvent_activity", problem, phase="L", species=["s0"],
                              analytical_solute_molality=1.0, observed=1.0, form="difference", scale=1.0)
        value = reg.predict(model, row).value
        assert value is not None
        row.observed = value
        rows.append(row)
    if failure:
        rows[1].observed, rows[1].scale = 1e300, 1e-300
    coordinate = reg.coordinate(p, [("k_ij", ("s0", "s1"), 1.0)], origin=0.0, scale=0.01, bounds=(-0.1, 0.1))
    results = [record(reg.fit(p, [coordinate], rows, controls=reg.FitControls(
        maximum_iterations=20, maximum_elapsed_time_seconds=30.0, workers=workers))) for workers in (1, 2)]
    assert results[0] == results[1]
    if failure:
        assert results[0]["failures"][0][0] == 1
    else:
        assert any(value != 0.0 for value in results[0]["optimizer_jacobian"])
