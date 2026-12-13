"""Independent homogeneous rows preserve scalar values and failure meaning."""
import copy
import math
import subprocess
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any, cast

import numpy as np
import pytest

from epcsaft import (
    DensityBranch, Mixture, ParameterError, Parameters, PressureActionDirection, PropertyObservable,
    Pure, State, StateBatch, StateStatus, trace,
)
from epcsaft.parameters import document_mapping
from tests.eos.test_association_diagnostics import water_parameters
from tests.eos.test_pressure_first_actions import compare_columns, ieee_bits
from tests.eos.test_state import _basic_model
from tests.equilibrium.test_density_diagnostics import _charged_density_model
from tests.native_inputs import parameters
from tests.packets import parameters_json

# A sequence reports domain violations once, as rows that name their state (test_parameter_document.py).
FIELDS = tuple(name for name in dir(State)
               if not name.startswith("_") and name != "domain_violations" and not callable(getattr(State, name)))


def plain(value: Any) -> Any:
    if value is None or isinstance(value, (str, bool, int, float)):
        return value
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, Mapping):
        return {k: plain(v) for k, v in value.items()}
    if hasattr(value, "name"):
        return value.name
    return {k: plain(getattr(value, k)) for k in dir(value) if not k.startswith("_") and not callable(getattr(value, k))}


def equal(actual: Any, expected: Any, field: str = "") -> None:
    if isinstance(expected, float):
        if not math.isfinite(expected):
            assert (math.isnan(actual) and math.isnan(expected)) or actual == expected
        else:
            scale = {"isothermal_compressibility": 1e-12, "isentropic_compressibility": 1e-12,
                     "isobaric_expansivity": 1e-6, "joule_thomson_coefficient": 1e-6}.get(field, 1.0)
            assert abs(actual - expected) <= 1e-10 * max(abs(expected), scale)
    elif isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            equal(actual[key], expected[key], field)
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected, strict=True):
            equal(a, b, field)
    else:
        assert actual == expected


def model_for(name: str) -> Mixture:
    if name in ("propane", "methane-ethane"):
        return _basic_model(name)
    if name == "salt":
        return Mixture(Parameters.from_json(parameters_json("figiel-yu-held-2025", 3),
                       components=("water", "sodium-cation", "chloride-anion")))
    pairs = [("k_ij", (0, 1), 0.0)]
    volume = math.sqrt(.032384 * .034868) * (math.sqrt(3.1771 * 3.0007) / ((3.1771 + 3.0007) / 2)) ** 3
    for edge, energy, size in [((0, 1), 2653.4, .032384), ((2, 3), 2500.7, .034868),
                               ((0, 3), 2577.05, volume), ((1, 2), 2577.05, volume)]:
        pairs.extend([("association_energy_over_k", edge, energy), ("association_volume", edge, size)])
    return Mixture(parameters(((46.068, 2.3827, 3.1771, 198.24), (18.015, 1.0656, 3.0007, 366.51)),
                   pairs=pairs, sites=((0, 0, 1, 1), (1, 1, 1, 1))))


def inputs(name: str, count: int) -> tuple[list[float], list[float], list[float], list[list[float]], str]:
    s = [k / (count - 1) for k in range(count)]
    if name == "salt":
        return ([298.15 + 5*t for t in s], [54000 + 1000*t for t in s], [1e5 + 1e5*t for t in s],
                [[.98-.02*t, .01+.01*t, .01+.01*t] for t in s], "liquid")
    if name == "association":
        return ([300 + 20*t for t in s], [18000 + 1000*t for t in s], [1e5 + 1e5*t for t in s],
                [[.4+.2*t, .6-.2*t] for t in s], "liquid")
    return ([280+40*t for t in s], [100+200*t for t in s],
            [1e5+(9e5 if name == "methane-ethane" else 1e5)*t for t in s],
            [[.3+.2*t, .7-.2*t] if name == "methane-ethane" else [1.] for t in s], "vapor")


@pytest.mark.parametrize("name", ["methane-ethane", "propane", "salt", "association"])
@pytest.mark.parametrize("chart", ["rho", "P"])
def test_state_arrays_preserve_scalar_values(name: str, chart: str) -> None:
    scalar, batch = model_for(name), model_for(name)
    temperatures, densities, pressures, compositions, phase = inputs(name, 100)
    values = densities if chart == "rho" else pressures
    rows = [scalar.state(t, rho=v if chart == "rho" else None, P=v if chart == "P" else None,
                         x=x, phase=phase, derived_properties=True)
            for t, v, x in zip(temperatures, values, compositions, strict=True)]
    result = batch.states(temperatures, rho=densities if chart == "rho" else None,
                          P=pressures if chart == "P" else None, x=compositions, phase=phase, derived_properties=True)
    assert result.status == [StateStatus.Available] * 100
    for field in FIELDS:
        equal(plain(getattr(result, field)), plain([getattr(r, field) for r in rows]), field)
    equal(plain(batch.counters()), plain(scalar.counters()))


def test_state_arrays_isolate_failures() -> None:
    model = model_for("salt")
    result = model.states([298.15] * 3, rho=55000., x=[[.98,.01,.01], [.98,.012,.008], [.98,.01,.01]])
    assert result.status == [StateStatus.Available, StateStatus.ParameterError, StateStatus.Available]
    assert result.pressure[1] is None and "charge sum" in result.cause[1]
    equal(result.pressure[2], model_for("salt").state(298.15, rho=55000., x=[.98,.01,.01]).pressure)
    doc = cast(dict[str, Any], copy.deepcopy(document_mapping(water_parameters())))
    doc["topology"]["edges"][0]["energy_over_k"]["value"]["magnitude"] = 100000.
    water = Pure(Parameters.from_mapping(doc, components=["water"]))
    sequence = water.states([100000., 298.15, 100000.], P=1e5, phase="liquid")
    assert sequence.status == [StateStatus.Available, StateStatus.EosError, StateStatus.Available]
    assert "water/a, water/b" in sequence.cause[1]
    equal(sequence.pressure[2], Pure(water.parameters).state(100000., P=1e5, phase="liquid").pressure)
    doc["topology"]["edges"][0]["energy_over_k"]["value"]["magnitude"] = 10000.
    interrupted = Pure(Parameters.from_mapping(doc, components=["water"]))
    fresh = Pure(interrupted.parameters).state(100000., rho=1.)
    recovered = interrupted.states([100000., 100., 100000.], rho=[1., 1e-5, 1.])
    assert recovered.status == [StateStatus.Available, StateStatus.EosError, StateStatus.Available]
    for field in FIELDS:
        equal(plain(getattr(recovered, field)[2]), plain(getattr(fresh, field)), field)
    ideal_doc = cast(dict[str, Any], copy.deepcopy(document_mapping(model_for("propane").parameters)))
    next(f for f in ideal_doc["model_families"] if f["kind"] == "base")["choice"] = "ideal-gas"
    ideal_doc["components"][0]["coefficients"] = []
    ideal_doc["components"][0]["fixed"]["charge_number"]["value"]["unit"] = "dimensionless"
    ideal = Pure(Parameters.from_mapping(ideal_doc))
    overflow = ideal.states([300., 1e308, 300.], P=1e5)
    assert overflow.status == [StateStatus.Available, StateStatus.DomainError, StateStatus.Available]
    with pytest.raises(ValueError) as error:
        ideal.state(1e308, P=1e5)
    assert overflow.cause[1] == str(error.value)
    equal(overflow.pressure[2], Pure(ideal.parameters).state(300., P=1e5).pressure)
    assert ideal.states([], rho=200.).rows == []
    with pytest.raises(ValueError, match="array length"):
        ideal.states([300., 310.], rho=[200., 300., 400.])
    with pytest.raises(ParameterError, match="workers must be nonnegative"):
        ideal.states([300.], rho=200., workers=-1)


def test_state_arrays_keep_optional_and_active_outputs() -> None:
    from epcsaft import ActiveParameter, ParameterFamily
    from tests.eos.test_permittivity_forms import DIELECTRIC, RHO, T, X, _dielectric

    neutral = Mixture(model_for("methane-ethane").parameters,
                      active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])])
    dielectric = Mixture(_dielectric(), active_parameters=DIELECTRIC)
    for model, temperature, density, x in [(neutral, 300., 200., [.4,.6]), (dielectric, T, RHO, list(X))]:
        result = model.states([temperature, temperature+1.], rho=density, x=x)
        for k, t in enumerate([temperature, temperature+1.]):
            scalar = model.state(t, rho=density, x=x)
            for field in FIELDS:
                equal(plain(getattr(result, field)[k]), plain(getattr(scalar, field)), field)
        assert result.total_enthalpy == [None, None]
    thermal = model_for("methane-ethane")
    result = thermal.states([300., 1200.], rho=200., x={"methane": .4, "ethane": .6}, derived_properties=True)
    assert result.total_enthalpy[0] is not None and result.total_enthalpy[1] is None
    assert result.residual_enthalpy[1] is not None



def state_snapshot(batch: StateBatch) -> Any:
    columns = (*FIELDS, "status", "cause", "domain_violations", "failure_record")
    records = plain({field: getattr(batch, field) for field in columns})
    return [row is not None for row in batch.rows], ieee_bits(records)


@pytest.mark.parametrize("name", ["propane", "association", "salt"])
def test_state_workers_preserve_values_and_failures(name: str) -> None:
    model = model_for(name)
    temperatures, _, pressures, compositions, phase = inputs(name, 24)
    # Keep the associating cases on one isotherm to exercise sample reuse.
    x = compositions[0]
    temperatures = [temperatures[0]] * len(pressures)
    pressures[3] = -1.0
    pressures[17] = 1e30
    if phase == "liquid":
        pressures[12] = pressures[13] = 1.0

    def evaluate(workers: int) -> StateBatch:
        return model.states(temperatures, P=pressures, x=x, phase=phase, derived_properties=True, workers=workers)

    serial = evaluate(1)
    assert any(row is not None for row in serial.rows)
    assert serial.rows[3] is None and serial.rows[17] is None
    for workers in (2, 8, 0):
        assert state_snapshot(evaluate(workers)) == state_snapshot(serial)
    if phase == "liquid":
        assert serial.status[12:14] == [StateStatus.PressurePrecisionLimited] * 2


def test_charged_isotherm_dense_screening_is_independent_of_workers() -> None:
    model = _charged_density_model(solvent_site_pair=True)

    def evaluate(workers: int) -> StateBatch:
        return model.states([120.0] * 3, P=[312e6, 292e6, 224e3],
                            x=[0.998, 0.001, 0.001], phase="liquid", workers=workers)

    serial = evaluate(1)
    for workers in (2, 8, 0):
        assert state_snapshot(evaluate(workers)) == state_snapshot(serial)
    assert serial.rows[2] is not None
    assert serial.rows[2].molar_density == pytest.approx(3786.7653635871243)


def test_coupled_isotherm_reuses_unseeded_site_coefficients() -> None:
    model = model_for("association")
    pressures = [1e5 + 1e5 * i / 99 for i in range(100)]

    def evaluate(workers: int) -> StateBatch:
        return model.states([300.0] * 100, P=pressures, x=[0.4, 0.6], phase="liquid", workers=workers)

    with trace() as capture:
        serial = evaluate(1)
    assert serial.status == [StateStatus.Available] * 100
    assert sum(span.name == "pressure_series_residual" for span in capture.spans) == 601
    expected = state_snapshot(serial)
    for workers in (2, 8, 0):
        assert state_snapshot(evaluate(workers)) == expected


@pytest.mark.parametrize("name", ["propane", "association", "salt"])
def test_pressure_first_action_workers_preserve_columns(name: str) -> None:
    model = model_for(name)
    temperatures, _, pressures, compositions, phase = inputs(name, 2)
    t, p, x = temperatures[0], pressures[0], compositions[0]
    directions = [PressureActionDirection(1.0 + i, 2.0 - i, [0.0] * len(x)) for i in range(9)]
    observables = [PropertyObservable.LogFugacityCoefficient, PropertyObservable.ResidualEnthalpy]
    serial = model.pressure_first_actions(t, p, x=x, phase=phase, observables=observables, directions=directions)
    assert all(batch.density_action for batch in serial)
    if name == "propane":
        with pytest.raises(ParameterError, match="workers must be nonnegative"):
            model.pressure_first_actions(t, p, x=x, phase=phase, observables=observables, directions=directions, workers=-1)
    branch = DensityBranch.Liquid if phase == "liquid" else DensityBranch.Vapor
    native = model._model
    refused = native.pressure_first_actions(t, p, x, branch, observables, directions, 1e-30)
    assert all(batch.diagnostics.first_numerical_failure is not None for batch in refused)
    for workers in (2, 8, 0):
        compare_columns(model.pressure_first_actions(
            t, p, x=x, phase=phase, observables=observables, directions=directions, workers=workers,
        ), serial)
        compare_columns(native.pressure_first_actions(t, p, x, branch, observables, directions, 1e-30, workers), refused)

    with trace() as capture:
        model.pressure_first_actions(t, p, x=x, phase=phase, observables=observables, directions=directions, workers=8)
    assert sum(span.name == "solve_density" for span in capture.spans) == 1


def test_array_materializes_owned_numeric_columns() -> None:
    model = model_for("salt")
    result = model.states([298.15] * 3, rho=55000., x=[[1., 0., 0.], [.98, .012, .008], [.98, .01, .01]], workers=2)
    for field, shape in (
        ("pressure", (3,)),
        ("requested_pressure", (3,)),
        ("residual_chemical_potential_over_rt", (3, 3)),
        ("site_fractions", (3, len(model.site_ids))),
        ("log_fugacity_parameter_derivative", (3, 0)),
    ):
        array = result.array(field)
        assert array.dtype == np.float64 and array.shape == shape
        assert array.flags.owndata and array.flags.c_contiguous
        expected = [row if row is not None or len(shape) == 1 else [None] * shape[1]
                    for row in getattr(result, field)]
        np.testing.assert_array_equal(array, np.array(expected, dtype=np.float64))
    result.array("pressure")[0] = 0.0
    assert result.array("pressure")[0] == result.pressure[0]
    assert model.states([], rho=55000., x=[1., 0., 0.]).array("fugacity").shape == (0, 3)
    failed = model.states([-1.0], rho=55000., x=[1., 0., 0.])
    np.testing.assert_array_equal(failed.array("fugacity"), np.full((1, 3), np.nan))
    with pytest.raises(ValueError, match="numeric StateBatch column"):
        result.array("status")


def test_state_batch_does_not_import_numpy_until_array_call() -> None:
    script = """
import sys
from tests.eos.test_state import _basic_model

assert 'numpy' not in sys.modules
batch = _basic_model('propane').states([300.0], rho=100.0, workers=2)
assert batch.pressure[0] is not None
assert 'numpy' not in sys.modules
assert batch.array('pressure').shape == (1,)
assert 'numpy' in sys.modules
"""
    subprocess.run([sys.executable, "-c", script], cwd=Path(__file__).resolve().parents[2], check=True)
