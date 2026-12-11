"""One methane/ethane bubble point per Ipopt linear solver (#507)."""

import os
import re
from pathlib import Path
from time import perf_counter_ns

import pytest

from epcsaft import Mixture, ParameterError, Parameters, trace
from epcsaft.equilibrium import (
    Amounts, EquilibriumResult, EquilibriumStart, EquilibriumWorkLimits, Free,
    Phase, Pinned, Problem, solve_equilibrium_starts,
)

from tests.packets import parameters_json

SOLVERS = ("dense", "mumps", "ma27", "ma57", "ma77", "ma86", "ma97", "pardiso", "pardisomkl", "spral", "wsmp")
SOLVER_ENV = "EPCSAFT_IPOPT_LINEAR_SOLVER"
OPTIONS_ENV = "EPCSAFT_IPOPT_OPTIONS_FILE"


@pytest.fixture(scope="module")
def bubble() -> tuple[Mixture, Problem]:
    model = Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane"),
    ))
    return model, Problem(
        phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))],
        T=180.0, P=Free(1.0e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
    )


def solve_bubble(bubble: tuple[Mixture, Problem]) -> tuple[EquilibriumResult, float]:
    # A declared start runs Ipopt even when the bubble rows admit a Newton solution.
    started = perf_counter_ns()
    batch = solve_equilibrium_starts(*bubble, [EquilibriumStart()], EquilibriumWorkLimits())
    elapsed_ms = (perf_counter_ns() - started) / 1e6
    result = batch.results[0]
    assert result is not None, batch.causes
    return result, elapsed_ms


@pytest.fixture(scope="module")
def mumps(bubble: tuple[Mixture, Problem]) -> tuple[EquilibriumResult, float]:
    with pytest.MonkeyPatch.context() as env:
        env.delenv(OPTIONS_ENV, raising=False)
        env.setenv(SOLVER_ENV, "mumps")
        result, elapsed_ms = solve_bubble(bubble)
    assert result.success and result.requested_tolerance_met and result.linear_solver == "mumps", result.message
    return result, elapsed_ms


def test_automatic_small_equilibrium_is_dense(
    bubble: tuple[Mixture, Problem], monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.delenv(SOLVER_ENV, raising=False)
    monkeypatch.delenv(OPTIONS_ENV, raising=False)
    result, _ = solve_bubble(bubble)
    assert result.success and result.requested_tolerance_met and result.linear_solver == "dense", result.message


@pytest.mark.parametrize(("file_options", "configured", "expected"), [
    ("print_level 0", None, ("dense",)),
    ("print_level 0", "mumps", ("mumps",)),
    ("linear_solver mumps", "dense", ("mumps",)),
    ("fixed_variable_treatment make_constraint", None, ("ma57", "mumps")),
])
def test_small_equilibrium_options_file(
    file_options: str, configured: str | None, expected: tuple[str, ...], bubble: tuple[Mixture, Problem],
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    if configured is None:
        monkeypatch.delenv(SOLVER_ENV, raising=False)
    else:
        monkeypatch.setenv(SOLVER_ENV, configured)
    options = tmp_path / "ipopt.opt"
    options.write_text(file_options + "\n", encoding="utf-8")
    monkeypatch.setenv(OPTIONS_ENV, str(options))
    result, _ = solve_bubble(bubble)
    assert result.success and result.requested_tolerance_met and result.linear_solver in expected, result.message


def _log_reports_solver(log_text: str, solver: str) -> bool:
    return re.search(rf"running with linear solver {re.escape(solver)}\b", log_text, re.IGNORECASE) is not None


@pytest.mark.parametrize("solver", SOLVERS)
def test_linear_solver(
    solver: str, bubble: tuple[Mixture, Problem], mumps: tuple[EquilibriumResult, float],
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    reference, elapsed_ms = mumps
    monkeypatch.delenv(OPTIONS_ENV, raising=False)
    monkeypatch.setenv(SOLVER_ENV, solver)
    log = tmp_path / f"{solver}.log"
    if solver == "ma77":
        monkeypatch.chdir(tmp_path)  # Ipopt gives MA77 fixed scratch names.
        options = tmp_path / "ma77.opt"
        options.write_text(
            f"ma77_print_level -1\noutput_file {log}\nfile_print_level 5\n",
            encoding="utf-8",
        )
        monkeypatch.setenv(OPTIONS_ENV, str(options))
    try:
        with trace(diagnostics=(solver == "dense"), ipopt_log=str(log)) as capture:
            result, elapsed_ms = solve_bubble(bubble)
    except ParameterError as error:
        if solver not in ("dense", "mumps") and (
            f"Ipopt linear solver '{solver}' cannot load" in str(error)
            or f"Ipopt linear solver '{solver}' is not linked" in str(error)
        ):
            pytest.skip(str(error))
        raise
    log_text = log.read_text(encoding="utf-8") if log.exists() else ""
    if solver == "pardiso" and not result.success and "Problem with Pardiso license" in log_text:
        pytest.skip("Ipopt reported a Pardiso license error")
    assert result.success and result.requested_tolerance_met, (result.solver_status, result.message)
    assert result.linear_solver == solver
    assert result.iterations > 0
    if solver == "dense":
        assert capture.trace is not None
        dense_events = [e for e in capture.trace.events if e.name == "dense_kkt_factorizations"]
        assert dense_events and dense_events[0].values[0] > 0.0
    else:
        assert _log_reports_solver(log_text, solver), log_text[:400]
    assert result.pressure is not None and reference.pressure is not None
    assert result.temperature is not None and reference.temperature is not None
    pressure_error = abs(result.pressure - reference.pressure) / reference.pressure
    temperature_error = abs(result.temperature - reference.temperature) / reference.temperature
    composition_error = max(abs(x - y) for x, y in zip(result.mole_fractions, reference.mole_fractions, strict=True))
    print(f"{solver}: {result.solver_status}, {elapsed_ms:.6f} ms, residual {result.convergence.residual:.6e}, "
          f"relative dP {pressure_error:.6e}, relative dT {temperature_error:.6e}, max dx {composition_error:.6e}")
    assert max(pressure_error, temperature_error, composition_error) <= 1e-10


@pytest.mark.parametrize(("solver", "library_env"), [
    ("bogus", ""), ("ma57", "EPCSAFT_HSL_LIBRARY"), ("ma86", "EPCSAFT_HSL_LIBRARY"),
    ("pardiso", "EPCSAFT_PARDISO_LIBRARY"),
])
def test_unavailable_linear_solver(
    solver: str, library_env: str, bubble: tuple[Mixture, Problem], monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    monkeypatch.delenv(OPTIONS_ENV, raising=False)
    monkeypatch.setenv(SOLVER_ENV, solver)
    missing = tmp_path / "missing.so"
    if library_env:
        monkeypatch.setenv(library_env, str(missing))
    log = tmp_path / f"{solver}-missing.log"
    try:
        with trace(ipopt_log=str(log)):
            result, _ = solve_bubble(bubble)
    except ParameterError as rejected:
        assert solver in str(rejected)
        if library_env:
            assert f"cannot load '{missing}'" in str(rejected)
        else:
            assert ", ".join(SOLVERS) in str(rejected)
        return
    # Linked MA57/MA86 legitimately solve without loading EPCSAFT_HSL_LIBRARY; a silent fallback must fail.
    log_text = log.read_text(encoding="utf-8") if log.exists() else ""
    if library_env == "EPCSAFT_HSL_LIBRARY" and result.success and _log_reports_solver(log_text, solver):
        pytest.skip(f"{solver} is statically linked into this Ipopt build")
    pytest.fail(f"Expected ParameterError for {solver} with {library_env}={missing}, got {result.linear_solver}")


def test_relative_library_path_tracks_working_directory(
    bubble: tuple[Mixture, Problem], monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    configured = os.environ.get("EPCSAFT_HSL_LIBRARY", "")
    if not configured or not Path(configured).is_file():
        pytest.skip("EPCSAFT_HSL_LIBRARY is not configured on this host")
    present_dir = tmp_path / "present"
    link_dir = tmp_path / "link_dir"
    empty_dir = tmp_path / "empty"
    vendor_version = tmp_path / "vendor" / "version"
    present_dir.mkdir()
    link_dir.mkdir()
    empty_dir.mkdir()
    vendor_version.mkdir(parents=True)
    target_lib = Path(configured).resolve()
    (present_dir / "libhsl.so").symlink_to(target_lib)
    (tmp_path / "vendor" / "libhsl.so").symlink_to(target_lib)
    (link_dir / "link").symlink_to(vendor_version)

    monkeypatch.delenv(OPTIONS_ENV, raising=False)
    monkeypatch.setenv(SOLVER_ENV, "ma86")
    for workdir, rel_path, tag in (
        (present_dir, "./libhsl.so", "direct"),
        (link_dir, "./link/../libhsl.so", "symlink-parent"),
    ):
        monkeypatch.chdir(workdir)
        monkeypatch.setenv("EPCSAFT_HSL_LIBRARY", rel_path)
        log_present = tmp_path / f"rel-{tag}.log"
        with trace(ipopt_log=str(log_present)):
            ok, _ = solve_bubble(bubble)
        assert ok.success and ok.linear_solver == "ma86"
        assert _log_reports_solver(log_present.read_text(encoding="utf-8"), "ma86")

    monkeypatch.setenv("EPCSAFT_HSL_LIBRARY", "./libhsl.so")
    monkeypatch.chdir(empty_dir)
    log_empty = tmp_path / "rel-empty.log"
    try:
        with trace(ipopt_log=str(log_empty)):
            res, _ = solve_bubble(bubble)
    except ParameterError as rejected:
        assert "cannot load" in str(rejected)
        return
    if res.success and _log_reports_solver(log_empty.read_text(encoding="utf-8") if log_empty.exists() else "", "ma86"):
        pytest.skip("ma86 is statically linked into this Ipopt build")
    pytest.fail(f"Expected ParameterError for missing ./libhsl.so in empty_dir, got {res.linear_solver}")
