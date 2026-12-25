"""Native result transport retains physical ordering, refusals and partial evidence."""

import json
import math
import subprocess
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from epcsaft import ActiveParameter, Mixture, ParameterFamily, StateBatch, _core, equilibrium as eq, regression
from tests.eos.test_state_arrays import model_for
from tests.equilibrium.test_continuation import bubble, mixture
from tests.native_inputs import budget
from tests.regression.test_fit import coordinates, manufactured, neutral_binary


def record(result: Any) -> dict[str, Any]:
    data: dict[str, Any] = json.loads(result.to_json(), parse_constant=pytest.fail)
    assert data == result.to_dict()
    assert data["kind"] == type(result).__name__ and data["provenance"]["version"]
    return data


def brine() -> StateBatch:
    return model_for("salt").states([298.15] * 2, P=1e5, phase="liquid", x=[[.98, .01, .01], [.98, .012, .008]])


def test_failed_equilibrium_without_state_exports() -> None:
    problem = replace(bubble(180.), P=1e5, phases=[eq.Phase("V", kind="vapor")])
    result = eq.solve_equilibrium(mixture(), problem, work_limit=1)
    assert "work budget exhausted" in result.message
    assert result.success is False and result.solved_feed_mol is None
    assert record(result)["confined_charge"] == []
    assert result.to_numpy()["attrs"]["confined_charge"] == []


@pytest.mark.parametrize("temperature", [1., 2.5, 5.])
def test_rejected_liquid_branch_exports_stationary_state(temperature: float) -> None:
    phases = [eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")]
    result = eq.solve_equilibrium(mixture(), replace(bubble(temperature), P=1e5, phases=phases))
    assert result.success is False and "liquid branch not admitted" in result.message
    assert result.solved_feed_mol == [0.5, 0.5]
    assert record(result)["confined_charge"] == []
    assert result.to_numpy()["attrs"]["confined_charge"] == []


def test_state_rows_keep_failed_and_unavailable_values() -> None:
    batch = brine()
    assert type(batch) is _core.StateBatch
    scalar = model_for("salt").state(298.15, P=1e5, phase="liquid", x=[.98, .01, .01])
    data = record(batch)
    assert data["pressure"] == [scalar.pressure, None] and data["units"]["pressure"] == "Pa"
    assert data["fugacity"] == [scalar.fugacity, None] and data["axes"]["component"] == [0, 1, 2]
    assert data["thermochemistry_status"][0] == "MissingRecord" and data["total_enthalpy"][0] is None
    arrays = batch.to_numpy()
    assert arrays["status"].tolist() == ["Available", "ParameterError"] and "charge sum" in arrays["cause"][1]
    assert math.isnan(arrays["pressure"][1]) and np.isnan(arrays["fugacity"][1]).all()
    assert arrays["component_property_status"][1].tolist() == [None] * 3
    arrays["pressure"][0] = -1.0
    assert batch.pressure[0] == scalar.pressure
    del batch
    assert arrays["fugacity"][0].tolist() == scalar.fugacity


def test_all_failed_batches_keep_native_widths() -> None:
    salt = model_for("salt").states([298.15], P=1e5, phase="liquid", x=[.98, .012, .008])
    active = Mixture(mixture().parameters, active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])])
    binary = active.states([180.0], rho=1.0, x=[.5, .4])
    for batch, cause in ((salt, "charge sum"), (binary, "composition sum")):
        data = record(batch)
        assert data["status"] == ["ParameterError"] and cause in data["cause"][0]
        assert data["fugacity"] == [None]
        arrays = batch.to_numpy()
        assert data["axes"] == arrays["attrs"]["axes"]
        for axis, field in (("component", "fugacity"), ("site", "site_fractions"),
                            ("parameter_column", "log_fugacity_parameter_derivative")):
            assert data["axes"][axis] == list(range(batch.array(field).shape[1]))
            assert np.isnan(arrays[field]).all()


def test_equilibrium_state_and_refusal() -> None:
    model = mixture()
    solved = eq.solve_equilibrium(model, bubble(180.0))
    assert type(solved) is _core.EquilibriumResult
    data = record(solved)
    assert data["axes"]["phase"] == ["L", "V"] and data["units"]["amounts"] == "mol"
    assert data["phase_fractions"] == [1.0, 0.0]
    assert solved.to_numpy()["mole_fractions"].tolist() == [solved.phase_mole_fractions(p) for p in range(2)]
    refused = eq.solve_equilibrium(model, bubble(180.0), work_limit=1)
    data = record(refused)
    assert not data["success"] and data["message"] == refused.message and data["pressure"] is None
    assert data["convergence"]["stop"] == "budget_exhausted" and data["convergence"]["residual"] is None
    assert data["nonfinite"]["/convergence/residual"] == "nan"
    assert np.isnan(refused.to_numpy()["pressure"])


def test_partial_trace_and_envelope_view() -> None:
    model = mixture()
    start = bubble(180.0)
    trace = eq.continue_equilibrium(model, start, bubble(181.0), eq.Continuation(
        initial_step=0.5, minimum_step=0.5, max_steps=2, max_retries_per_step=1))
    data = record(trace)
    assert data["stop"] == "step_too_small" and data["cause_stop"] == "branch_lost"
    assert data["cause_message"] == trace.cause_message and data["states"][0]["pressure"] == trace.states[0].pressure
    assert trace.to_numpy()["path_values"].tolist() == [0.0]
    condition = eq.EnvelopeCondition()
    condition.kind, condition.target = eq.EnvelopeCoordinate.LogTemperature, math.log(180.0)
    envelope = replace(start, T=eq.Free(180.0), envelope=condition)
    path = eq.continue_equilibrium(model, envelope, envelope, eq.Continuation(
        initial_step=0.5, minimum_step=1e-6, max_steps=2, max_retries_per_step=2,
        envelope_max_log_step=0.05, envelope_straddle=0.01))
    view = eq.EnvelopeResult(path)
    assert view is path and type(path) is _core.ContinuationResult
    data = record(view)
    assert data["stop"] == "budget_exhausted" and len(data["states"]) == 3
    arrays = view.to_numpy()
    assert arrays["condition_kind"].tolist() == [getattr(c.kind, "name") for c in path.conditions]
    assert arrays["path_values"].tolist() == [c.target for c in path.conditions]
    assert arrays["phase_point"].tolist() == [0, 0, 1, 1, 2, 2]
    assert arrays["phase_label"].tolist() == ["L", "V"] * 3
    assert arrays["mole_fractions"].tolist() == [s.phase_mole_fractions(i) for s in path.states for i in range(2)]


def test_ragged_phase_samples_follow_point_order(monkeypatch: pytest.MonkeyPatch) -> None:
    # Native continuation fixes the topology. Exercise the table projection
    # with a second, single-phase native record on the same component axis.
    model = mixture()
    start = bubble(180.0)
    path = eq.continue_equilibrium(model, start, bubble(181.0), eq.Continuation(
        initial_step=0.25, minimum_step=0.25, max_steps=1, max_retries_per_step=1))
    liquid = eq.solve_equilibrium(model, replace(start, P=2e6, phases=[eq.Phase("L", kind="liquid")]))
    data = path.to_dict()
    data["states"][1] = liquid.to_dict()
    data["axes"]["phase"][1] = ["L"]
    monkeypatch.setattr(path, "to_dict", lambda: data)
    arrays = path.to_numpy()
    assert arrays["phase_point"].tolist() == [0, 0, 1]
    assert arrays["phase_label"].tolist() == ["L", "V", "L"]
    assert arrays["mole_fractions"].tolist()[-1] == liquid.phase_mole_fractions(0)


def test_fit_includes_excluded_observation_and_covariance() -> None:
    _, rows = manufactured()
    start = neutral_binary()
    result = regression.fit(start, coordinates(start), rows, weights=[1, 1, 1, 1, 0], controls=budget())
    assert type(result) is _core.FitResult
    data = record(result)
    assert [a["family"] for a in data["chart"]["active"]] == ["DispersionEnergyOverK", "Kij"]
    assert data["covariance"]["objective_rows"] == [0, 1, 2, 3] and data["covariance"]["status"] == "available"
    arrays = result.to_numpy()
    assert arrays["statuses"][-1] == "Available" and arrays["robust_weights"][-1] == 0
    assert arrays["predictions"].tolist() == result.predictions and arrays["predictions"][-1] > 0
    assert arrays["physical_jacobian"].shape == (5, 2)
    assert arrays["covariance_physical"].shape == (2, 2)
    assert arrays["covariance_physical"].ravel().tolist() == result.covariance.physical


def test_failed_fit_retains_row_causes_without_inventing_predictions() -> None:
    start = neutral_binary()
    row = regression.density(start, 200.0, 1e10, {"s0": 0.5, "s1": 0.5}, phase="liquid",
                             observed=1.0, form="log_ratio", mass_basis=False)
    failed = regression.fit(start, coordinates(start), [row] * 3, weights=[0, 1, 1], controls=budget())
    data = record(failed)
    assert not data["usable"] and data["predictions"] == [] and data["covariance"]["optimizer"] == []
    assert failed.to_numpy()["statuses"].tolist() == ["NotEvaluated", "DensityUnavailable", "NotEvaluated"]
    assert data["failures"][0]["observation"] == 1 and data["message"] == failed.message


def test_pandas_keeps_row_index_and_metadata() -> None:
    pytest.importorskip("pandas")
    frame = brine().to_pandas()
    assert frame.index.name == "row" and frame.index.tolist() == [0, 1]
    assert frame.attrs["units"]["fugacity"] == "Pa" and len(frame.loc[0, "fugacity"]) == 3
    assert frame.loc[1, "status"] == "ParameterError" and math.isnan(frame.loc[1, "pressure"])


def test_xarray_keeps_coordinates_and_causes() -> None:
    pytest.importorskip("xarray")
    ds = brine().to_xarray()
    assert ds.fugacity.dims == ("row", "component") and ds.fugacity.attrs["units"] == "Pa"
    assert ds.sizes["component"] == 3 and "charge sum" in ds.cause.values[1]
    assert ds.partial_molar_volume.isnull().all()


def test_no_optional_imports_until_requested() -> None:
    subprocess.run([sys.executable, "-c", """
import sys
for package in ("pandas", "xarray", "numpy"):
    sys.modules[package] = None
from epcsaft.equilibrium import solve_equilibrium
from tests.equilibrium.test_continuation import mixture, bubble
batch = mixture().states([180.0], rho=1.0, x=[.5, .4])
assert batch.to_json() and batch.to_dict()["axes"]["component"] == [0, 1]
result = solve_equilibrium(mixture(), bubble(180.0))
assert result.to_json() and result.to_dict()["pressure"] == result.pressure
for method in (result.to_numpy, result.to_pandas, result.to_xarray):
    try:
        method()
    except ImportError as error:
        assert "epcsaft[tables]" in str(error)
    else:
        raise AssertionError(method)
"""], cwd=Path(__file__).parents[1], check=True)


def test_spinodal_export_keeps_inherited_mode_and_initial_guess() -> None:
    declaration = eq.SpinodalDeclaration()
    declaration.density_guess_mol_per_m3 = 4000.0
    declaration.density_nodes = [100.0 * 200.0 ** (k / 80) for k in range(81)]
    problem = replace(bubble(250.0), phases=[eq.Phase("F", kind="liquid")], spinodal=declaration, row_tolerance=1e-11)
    result = eq.solve_equilibrium(mixture(), problem)
    assert result.success and result.spinodal is not None, result.message
    data = record(result)
    assert data["spinodal"]["eigenvalues"] == result.spinodal.eigenvalues
    assert data["spinodal"]["mode"] == result.spinodal.mode
    assert data["spinodal"]["rank"] == result.spinodal.rank
    assert data["declaration"]["spinodal"]["density_guess_mol_per_m3"] == declaration.density_guess_mol_per_m3
