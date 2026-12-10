"""One methane/ethane bubble point per Ipopt linear solver (#507)."""

from contextlib import nullcontext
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


@pytest.mark.parametrize("solver", SOLVERS)
def test_linear_solver(
    solver: str, bubble: tuple[Mixture, Problem], mumps: tuple[EquilibriumResult, float],
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    reference, elapsed_ms = mumps
    monkeypatch.delenv(OPTIONS_ENV, raising=False)
    monkeypatch.setenv(SOLVER_ENV, solver)
    if solver == "ma77":
        monkeypatch.chdir(tmp_path)  # Ipopt gives MA77 fixed scratch names.
        options = tmp_path / "ma77.opt"
        options.write_text("ma77_print_level -1\n", encoding="utf-8")
        monkeypatch.setenv(OPTIONS_ENV, str(options))
    log = tmp_path / "pardiso.log"
    if solver == "mumps":
        result = reference
    else:
        try:
            with trace(ipopt_log=str(log)) if solver == "pardiso" else nullcontext():
                result, elapsed_ms = solve_bubble(bubble)
        except ParameterError as error:
            if solver not in ("dense", "mumps") and (
                f"Ipopt linear solver '{solver}' cannot load" in str(error)
                or f"Ipopt linear solver '{solver}' is not linked" in str(error)
            ):
                pytest.skip(str(error))
            raise
    if solver == "pardiso" and not result.success and log.exists():
        if "Problem with Pardiso license" in log.read_text(encoding="utf-8"):
            pytest.skip("Ipopt reported a Pardiso license error")
    assert result.success and result.requested_tolerance_met, (result.solver_status, result.message)
    assert result.linear_solver == solver
    assert result.iterations > 0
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
    with pytest.raises(ParameterError, match=solver) as rejected:
        solve_bubble(bubble)
    if library_env:
        assert f"cannot load '{missing}'" in str(rejected.value)
    else:
        assert ", ".join(SOLVERS) in str(rejected.value)
