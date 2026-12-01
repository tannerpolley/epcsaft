"""Bitwise equivalence of independent pressure actions to singleton requests (#395)."""

import gzip
import json
import struct
from pathlib import Path

import pytest

import epcsaft
from epcsaft import PressureActionDirection, PropertyActionStatus

T, P = 313.15, 101325.0
OBSERVABLES = (epcsaft.PropertyObservable.LogFugacityCoefficient,)
CHARGE = (0, 0, 0, 1, -1, -1, -2, 1, -1)
WATER, MEAH, OH = 2, 3, 8


def mea_f1():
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

    def direction(j):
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


def fields(obj, names):
    return {name: getattr(obj, name) for name in names.split()}


def rank(record):
    if record is None:
        return None

    def observation(item):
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


def convergence(record):
    if record is None:
        return None

    def criterion(tolerance):
        if tolerance is None:
            return None
        return dict(
            fields(tolerance, "name value source factor"),
            category=tolerance.category.name,
            upstream=criterion(tolerance.upstream),
        )

    return dict(
        fields(
            record,
            "residual floor amplification contraction iterations evaluations cause backward_error",
        ),
        stop=record.stop.name,
        limit=record.limit.name,
        criterion=criterion(record.criterion),
        rank=rank(record.rank),
    )


def column(batch):
    diagnostics = batch.diagnostics
    return {
        **fields(
            batch,
            "molar_density density_action density_mixed_action density_message maximum_energy_order",
        ),
        "density_status": batch.density_status.name,
        "density_convergence": convergence(batch.density_convergence),
        "results": [
            dict(
                fields(row, "component value action energy_order"),
                observable=row.observable.name,
                status=row.status.name,
            )
            for row in batch.results
        ],
        "diagnostics": {
            **fields(
                diagnostics,
                "site_rank site_pivot_ratio association_residual pressure_density_derivative "
                "pressure_residual stability_determinant stable_root_count",
            ),
            "branch": diagnostics.branch.name,
            "returned_branch": diagnostics.returned_branch.name,
            "site_conditioning": rank(diagnostics.site_conditioning),
            "first_numerical_failure": convergence(diagnostics.first_numerical_failure),
        },
    }


def ieee_bits(value):
    if isinstance(value, float):
        return struct.pack(">d", value)
    if isinstance(value, dict):
        return {k: ieee_bits(v) for k, v in value.items()}
    if isinstance(value, list):
        return [ieee_bits(v) for v in value]
    return value


def compare_columns(batches, scalar):
    assert ieee_bits([column(batch) for batch in batches]) == ieee_bits(
        [column(batch) for batch in scalar]
    )


@pytest.mark.parametrize("anchored", [True, False], ids=["anchored", "unanchored"])
def test_pressure_first_actions_match_singletons(anchored):
    model, x, directions = mea_f1()
    anchor = model.state(T, P=P, x=x, phase="liquid") if anchored else None
    state = dict(x=x, phase="liquid", observables=OBSERVABLES, anchor=anchor)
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


def test_pressure_first_actions_keep_columns_after_ionic_insertion():
    model, x, directions = mea_f1()
    x[MEAH] -= x[OH]
    x[WATER] += 2 * x[OH]
    x[OH] = 0.0
    anchor = model.state(T, P=P, x=x, phase="liquid")
    state = dict(x=x, phase="liquid", observables=OBSERVABLES, anchor=anchor)
    requested = [directions[i] for i in (0, 3, 8, 1)]
    scalar = [model.pressure_actions(T, P, **state, directions=[d]) for d in requested]
    assert [batch.density_status for batch in scalar] == [
        PropertyActionStatus.Available
    ] * 2 + [
        PropertyActionStatus.IonicInsertion,
        PropertyActionStatus.Available,
    ]
    assert not scalar[2].density_action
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


def test_pressure_first_actions_keep_density_failure():
    model, x, directions = mea_f1()
    native = model._model
    state = (T, P, x, epcsaft.DensityBranch.Liquid, OBSERVABLES)
    scalar = native.pressure_actions(*state, directions[:1], 1e-12)
    assert scalar.density_status == PropertyActionStatus.DensityUnavailable
    assert (
        scalar.density_convergence is not None
        and scalar.density_convergence.stop.name == "left_domain"
    )
    assert scalar.diagnostics.first_numerical_failure is not None
    with epcsaft.trace() as trace:
        batches = native.pressure_first_actions(*state, directions, 1e-12)
    compare_columns(batches, [scalar] * len(directions))
    assert sum(span.name == "solve_density" for span in trace.spans) == 1


def test_pressure_first_actions_validate_every_direction_before_density():
    model, x, directions = mea_f1()
    state = dict(x=x, phase="liquid", observables=OBSERVABLES)
    invalid = PressureActionDirection(0.0, 0.0, [0, 0, -1, 1, 0, 0, 0, 0, 0])
    with (
        epcsaft.trace() as trace,
        pytest.raises(epcsaft.ParameterError, match=r"direction\[9\].*charge balance"),
    ):
        model.pressure_first_actions(T, P, **state, directions=[*directions, invalid])
    assert not any(span.name == "solve_density" for span in trace.spans)
