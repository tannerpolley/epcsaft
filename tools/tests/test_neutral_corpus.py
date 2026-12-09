"""A head restoring accepted bubble states must still agree on shared rows."""
from copy import deepcopy
from pathlib import Path
import runpy

import pytest


CORPUS = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'check-equilibrium-corpora'))
PRESSURES = [1e5, 1e6, 2.02606e6, 3e6, 5e6, 6.75e6, 7e6]


def row(temperature, pressure, success):
    return dict(T=temperature, P0=pressure, success=success, residual=1e-12, criterion=1e-10,
                P=[6.8e6] if success else [], rho=[11000, 9000] if success else [],
                x=[0.5, 0.5, 0.51, 0.49] if success else [],
                numerical_estimates=dict(pressure=[], densities=[], composition=[]))


@pytest.fixture
def accepted_rows():
    return [row(t, p, t < 266.5) for t in (240, 250, 255, 260, 262, 264, 265, 265.5, 265.95, 266.5) for p in PRESSURES]


def broken_base(rows):
    return [row(r['T'], r['P0'], False) if r['T'] == 265.95 and r['P0'] <= 5e6 else deepcopy(r) for r in rows]


def test_green_base_and_restored_head(accepted_rows):
    compare = CORPUS['neutral_problems']
    assert not compare(accepted_rows, deepcopy(accepted_rows), [])
    assert not compare(broken_base(accepted_rows), accepted_rows, [])


@pytest.mark.parametrize(('side', 'index', 'change', 'problem'), [
    ('A', 63, {'success': True}, {'corpus': 'A neutral', 'key': 'successes'}),
    ('B', 56, {'success': False}, {'corpus': 'B neutral', 'key': 'successes'}),
    ('B', 56, {'residual': 2e-10}, {'corpus': 'B neutral', 'row': 56}),
    ('B', 56, {'residual': 1e-5, 'criterion': 1e-4}, {'corpus': 'B neutral', 'row': 56, 'key': 'criterion'}),
    ('B', 56, {'residual': 1.006e-10, 'criterion': 1.008e-10}, {'corpus': 'B neutral', 'row': 56, 'key': 'criterion'}),
    ('B', 56, {'P': []}, {'corpus': 'B neutral', 'row': 56, 'key': 'P'}),
    ('B', 56, {'P': [float('nan')]}, {'corpus': 'B neutral', 'row': 56, 'key': 'P'}),
    ('B', 56, {'rho': [9000.0, 9000.0]}, {'corpus': 'B neutral', 'row': 56, 'key': 'rho'}),
    ('B', 56, {'rho': [9000.0, 11000.0]}, {'corpus': 'B neutral', 'row': 56, 'key': 'rho'}),
    ('B', 56, {'x': [0.5, 0.5, 1.2, -0.2]}, {'corpus': 'B neutral', 'row': 56, 'key': 'x'}),
    ('B', 56, {'x': [1.0, 1.0, 0.0, 0.0]}, {'corpus': 'B neutral', 'row': 56, 'key': 'x'}),
    ('B', 0, {'P': [6.800001e6]}, {'row': 0, 'key': 'P'}),
    ('B', 63, {'P': [6.8e6]}, {'row': 63, 'key': 'P'}),
    ('A', 56, {'P0': 2e5}, {'row': 56, 'key': 'P0'}),
])
def test_repair_keeps_other_gates(accepted_rows, side, index, change, problem):
    a, b = broken_base(accepted_rows), accepted_rows
    (a if side == 'A' else b)[index].update(change)
    found = CORPUS['neutral_problems'](a, b, [])
    assert any(problem.items() <= difference.items() for difference in found)


def test_recovered_head_still_requires_estimates(accepted_rows):
    a = broken_base(accepted_rows)
    del accepted_rows[56]['numerical_estimates']
    with pytest.raises(ValueError, match='lacks error estimates'):
        CORPUS['neutral_problems'](a, accepted_rows, [])
