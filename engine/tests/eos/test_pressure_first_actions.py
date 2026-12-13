"""Bitwise equivalence of independent pressure actions to singleton requests (#395)."""

import gzip
import json
import math
import struct
from pathlib import Path
from typing import Any, cast

import pytest

import epcsaft
from epcsaft import (
    PressureActionDirection,
    PropertyActionBatch,
    PropertyActionStatus,
    _core,
)

T, P = 313.15, 101325.0
OBSERVABLES = (epcsaft.PropertyObservable.LogFugacityCoefficient,)
CHARGE = (0, 0, 0, 1, -1, -1, -2, 1, -1)
WATER, MEAH, OH = 2, 3, 8


def mea_f1() -> tuple[epcsaft.Mixture, list[float], list[PressureActionDirection]]:
    packet = Path(__file__).resolve().parents[3] / "tools/fixtures/mea-f1.json.gz"
    with gzip.open(packet, "rt") as stream:
        mapping = json.load(stream)["parameters"]
    mapping["topology"]["no_cross_association"] = [
        {
            "component_id_a": "carbon-dioxide",
            "component_id_b": "monoethanolamine",
            "provenance": {
                "source_id": "mea-f1",
                "locator": "tools/fixtures/mea-f1.json.gz: no CO2/MEA edge",
            },
        }
    ]
    model = epcsaft.Mixture(epcsaft.Parameters.from_mapping(mapping))
    assert (
        model.component_ids[WATER],
        model.component_ids[MEAH],
        model.component_ids[OH],
    ) == (
        "water",
        "protonated-monoethanolamine",
        "hydroxide-anion",
    )
    raw = [1e-5, 0.0450, 0.8880, 0.0, 0.0300, 0.0030, 2e-4, 1e-11, 1e-5]
    raw[MEAH] = -sum(z * x for z, x in zip(CHARGE, raw, strict=True) if z != 1) - raw[7]
    x = [v / sum(raw) for v in raw]

    def direction(j: int) -> PressureActionDirection:
        dx = [0.0] * len(CHARGE)
        if j >= 2:
            dx[j - 2] = 1.0
            dx[MEAH] -= sum(z * v for z, v in zip(CHARGE, dx, strict=True))
            dx[WATER] -= sum(dx)
        return PressureActionDirection(float(j == 0), float(j == 1), dx)

    return (
        model,
        x,
        [
            direction(j)
            for j in range(2 + len(CHARGE))
            if j not in (WATER + 2, MEAH + 2)
        ],
    )


def fields(obj: object, names: str) -> dict[str, Any]:
    return {name: getattr(obj, name) for name in names.split()}


def enum_name(member: object) -> str:
    return cast(str, getattr(member, "name"))


def rank(record: _core.NumericalRank | None) -> dict[str, Any] | None:
    if record is None:
        return None

    def observation(
        item: _core.ConditioningObservation | None,
    ) -> dict[str, Any] | None:
        return (
            None
            if item is None
            else fields(
                item,
                (
                    "operation basis norm method cause point_kind criterion dimension rank precision_bits "
                    "attempt stage iteration threshold condition matrix_norm error criterion_value export_displacement "
                    "coordinates row_scale column_scale controls phase component available"
                ),
            )
        )

    return dict(
        fields(record, "basis dimension rank threshold"),
        observation=observation(record.observation),
        first_conditioning_warning=observation(record.first_conditioning_warning),
    )


def convergence(record: _core.Convergence | None) -> dict[str, Any] | None:
    if record is None:
        return None

    def criterion(tolerance: _core.Tolerance | None) -> dict[str, Any] | None:
        if tolerance is None:
            return None
        return dict(
            fields(tolerance, "name value source factor"),
            category=enum_name(tolerance.category),
            upstream=criterion(tolerance.upstream),
        )

    return dict(
        fields(
            record,
            "residual floor amplification contraction iterations evaluations cause backward_error",
        ),
        stop=enum_name(record.stop),
        limit=enum_name(record.limit),
        criterion=criterion(record.criterion),
        rank=rank(record.rank),
    )


def column(batch: PropertyActionBatch) -> dict[str, Any]:
    diagnostics = batch.diagnostics
    return {
        **fields(
            batch,
            "molar_density density_action density_mixed_action density_message maximum_energy_order",
        ),
        "density_status": enum_name(batch.density_status),
        "density_convergence": convergence(batch.density_convergence),
        "results": [
            dict(
                fields(row, "component value action energy_order"),
                observable=enum_name(row.observable),
                status=enum_name(row.status),
            )
            for row in batch.results
        ],
        "diagnostics": {
            **fields(
                diagnostics,
                "site_rank site_pivot_ratio association_residual pressure_density_derivative "
                "pressure_residual stability_determinant stable_root_count",
            ),
            "branch": enum_name(diagnostics.branch),
            "returned_branch": enum_name(diagnostics.returned_branch),
            "site_conditioning": rank(diagnostics.site_conditioning),
            "first_numerical_failure": convergence(diagnostics.first_numerical_failure),
        },
    }


def ieee_bits(value: Any) -> Any:
    if isinstance(value, float):
        return struct.pack(">d", value)
    if isinstance(value, dict):
        return {k: ieee_bits(v) for k, v in value.items()}
    if isinstance(value, list):
        return [ieee_bits(v) for v in value]
    return value


def compare_columns(
    batches: list[PropertyActionBatch], scalar: list[PropertyActionBatch]
) -> None:
    assert ieee_bits([column(batch) for batch in batches]) == ieee_bits(
        [column(batch) for batch in scalar]
    )


@pytest.mark.parametrize("anchored", [True, False], ids=["anchored", "unanchored"])
def test_pressure_first_actions_match_singletons(anchored: bool) -> None:
    model, x, directions = mea_f1()
    anchor = model.state(T, P=P, x=x, phase="liquid") if anchored else None
    state: dict[str, Any] = dict(
        x=x, phase="liquid", observables=OBSERVABLES, anchor=anchor
    )
    scalar = [model.pressure_actions(T, P, **state, directions=[d]) for d in directions]
    assert all(
        batch.density_status == PropertyActionStatus.Available
        and len(batch.density_action) == 1
        and all(row.status == PropertyActionStatus.Available for row in batch.results)
        for batch in scalar
    )
    compare_columns(
        model.pressure_first_actions(T, P, **state, directions=directions), scalar
    )

    permutation = [8, 2, 1, 5, 4, 7, 3, 6, 0]
    compare_columns(
        model.pressure_first_actions(
            T, P, **state, directions=[directions[i] for i in permutation]
        ),
        [scalar[i] for i in permutation],
    )


def test_pressure_first_actions_include_zero_ion_at_positive_ionic_strength() -> None:
    model, x, directions = mea_f1()
    x[MEAH] -= x[OH]
    x[WATER] += 2 * x[OH]
    x[OH] = 0.0
    anchor = model.state(T, P=P, x=x, phase="liquid")
    state: dict[str, Any] = dict(
        x=x, phase="liquid", observables=OBSERVABLES, anchor=anchor
    )
    requested = [directions[i] for i in (0, 3, 8, 1)]
    scalar = [model.pressure_actions(T, P, **state, directions=[d]) for d in requested]
    assert all(batch.density_status == PropertyActionStatus.Available for batch in scalar)
    assert len(scalar[2].density_action) == 1 and math.isfinite(scalar[2].density_action[0])
    compare_columns(
        model.pressure_first_actions(T, P, **state, directions=requested), scalar
    )
    permutation = [2, 1, 0, 3]
    compare_columns(
        model.pressure_first_actions(
            T, P, **state, directions=[requested[i] for i in permutation]
        ),
        [scalar[i] for i in permutation],
    )


def test_pressure_first_actions_keep_density_failure() -> None:
    model, x, directions = mea_f1()
    native = model._model
    state = (T, P, x, epcsaft.DensityBranch.Liquid, OBSERVABLES)
    scalar = native.pressure_actions(*state, directions[:1], 1e-12)
    assert scalar.density_status == PropertyActionStatus.DensityUnavailable
    assert (
        scalar.density_convergence is not None
        and scalar.density_convergence.stop == _core.Stop.left_domain
    )
    assert scalar.diagnostics.first_numerical_failure is not None
    with epcsaft.trace() as trace:
        batches = native.pressure_first_actions(*state, directions, 1e-12)
    compare_columns(batches, [scalar] * len(directions))
    assert sum(span.name == "solve_density" for span in trace.spans) == 1


def test_pressure_first_actions_validate_every_direction_before_density() -> None:
    model, x, directions = mea_f1()
    state: dict[str, Any] = dict(x=x, phase="liquid", observables=OBSERVABLES)
    invalid = PressureActionDirection(0.0, 0.0, [0, 0, -1, 1, 0, 0, 0, 0, 0])
    with (
        epcsaft.trace() as trace,
        pytest.raises(epcsaft.ParameterError, match=r"direction\[9\].*charge balance"),
    ):
        model.pressure_first_actions(T, P, **state, directions=[*directions, invalid])
    assert not any(span.name == "solve_density" for span in trace.spans)


def test_pressure_control_and_achieved_compressibility(evidence: Any) -> None:
    from tests.packets import parameters_json

    params = epcsaft.Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",))
    model = epcsaft.Pure(params, solver_options={"DENSITY_ROOT_RESIDUAL": 1e-7})
    state = model.state(200, P=1e6, phase="vapor")
    assert abs(state.pressure - 1e6) / (state.molar_density * epcsaft.GAS_CONSTANT_J_PER_MOL_K * 200) > 1e-10
    assert state.log_fugacity_coefficient is not None
    evidence.observe("methane/control", target_pa=1e6, achieved_pa=state.pressure, rho=state.molar_density,
                     z=state.compressibility_factor, log_phi=state.log_fugacity_coefficient)
    o = epcsaft.PropertyObservable
    rows = [o.Pressure, o.CompressibilityFactor, o.LogFugacityCoefficient]
    d = PressureActionDirection(temperature=1, pressure=1234)
    for order, expected in enumerate((None, 1234, 0, 0)):
        control, z, phi = model.pressure_actions(200, 1e6, phase="vapor", observables=rows, directions=[d] * order).results
        assert control.value == 1e6 and control.action == expected and control.energy_order == 0
        assert z.value == pytest.approx(state.compressibility_factor, rel=1e-10, abs=0)
        assert phi.value == pytest.approx(state.log_fugacity_coefficient[0], rel=1e-10, abs=0)
        assert z.energy_order == phi.energy_order == order + 1


def test_response_actions_match_clapeyron(evidence: Any) -> None:
    from tests.eos.test_state import _CLAPEYRON, _basic_model

    model = _basic_model("methane-ethane")
    x = (0.4, 0.6)
    ref, _ = _CLAPEYRON["methane-ethane", 200.0, x]
    o = epcsaft.PropertyObservable
    rows = [o.SpeedOfSound, o.IsothermalCompressibility, o.IsobaricExpansivity, o.JouleThomsonCoefficient]
    axes = [PressureActionDirection(temperature=1, composition=(0, 0)), PressureActionDirection(pressure=1, composition=(0, 0))]
    batch = model.pressure_first_actions(300, ref[0], x=x, phase="vapor", observables=rows, directions=axes)
    dense = model.pressure_derivatives(300, ref[0], x=x, phase="vapor", observables=rows, axes=axes)
    assert dense.hessian == []
    for i, expected in enumerate((ref[7], ref[3], ref[4], ref[8])):
        row = batch[0].results[i]
        assert row.value == pytest.approx(expected, rel=1e-10, abs=0)
        assert row.action is not None and row.action == dense.jacobian[i][0].action
        assert dense.jacobian[i][1].action == batch[1].results[i].action
        evidence.observe(f"Clapeyron-0.6.29/{enum_name(row.observable)}", model=row.value, reference=expected)
