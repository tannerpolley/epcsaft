"""Installed consumer compatibility and frozen ASL wire records."""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from pyomo.environ import ConcreteModel, units  # type: ignore[import-untyped]

from epcsaft.eos import property_asl_record
from tests.eos.test_asl_property_record import CHARGED, charged, property_fgh
from tests.equilibrium.test_asl_equilibrium_record import (
    G0, THETA0, TP0, callback_row, check_equilibrium_row, record,
)

from tests.native_inputs import water_isobutanol

pytestmark = pytest.mark.release
FIXTURES = Path(__file__).parent / "fixtures" / "asl"


def test_cyipopt_then_engine_in_c_locale() -> None:
    if importlib.util.find_spec("cyipopt") is None:
        pytest.skip("cyipopt is not installed")
    subprocess.run(
        [sys.executable, "-c", """
import locale
import cyipopt
import epcsaft

assert locale.setlocale(locale.LC_ALL) == "C"
assert epcsaft.Parameters is not None
"""],
        env={**os.environ, "LC_ALL": "C", "PYTHONUTF8": "0"},
        timeout=120,
        check=True,
    )


def test_pse_wrapper_with_candidate_wheel() -> None:
    pse = pytest.importorskip("epcsaft_pse")
    model = charged("NaCl")
    assert model.parameters.charge_numbers == (0, 1, -1)
    m = ConcreteModel()
    weight = dict(zip(model.component_ids, CHARGED["NaCl"][2], strict=True))
    m.brine = pse.EpcsaftBlock(
        model=model,
        phase="liquid",
        state={"temperature": 298.15 * units.K, "pressure": 1e5 * units.Pa},
        composition={key: amount * units.mol / units.s for key, amount in weight.items()},
        counter_ion="chloride-anion",
        outputs={("density", None): None},
    )
    audit = m.brine.audit()
    assert audit["charge"]["status"] == "passed"
    assert audit["endpoint"]["status"] in {"passed", "unclassified"}
    assert audit["endpoint"]["result"].molar_density == pytest.approx(56095.516708453106, rel=1e-10)


def test_frozen_equilibrium_v9() -> None:
    text = (FIXTURES / "equilibrium.v9.txt").read_text(encoding="utf-8")
    assert record(water_isobutanol()) == text
    row = callback_row(text, [*TP0, *G0, *THETA0], 0)
    # Phase 0 water amount, d(amount)/d(feed isobutanol), and d²(amount)/d(k_ij)².
    expected = [0.24903254738636155, 0.8424900963910295, 266.7012432222956]
    for got, want in zip((row[0], row[4], row[21]), expected, strict=True):
        check_equilibrium_row([got], [want], "equilibrium v9")


def test_frozen_property_v5() -> None:
    text = (FIXTURES / "property.v5.txt").read_text(encoding="utf-8")
    assert property_asl_record(charged("NaCl")) == text
    value, gradient, hessian = property_fgh(text, [298.15, 1e5, *CHARGED["NaCl"][2]], 0, 2)
    assert np.isfinite(gradient).all() and np.isfinite(hessian).all()
    assert value == pytest.approx(56095.516708453106, rel=1e-10)
    assert gradient[0] == pytest.approx(-16.0419188, rel=1e-8)
    assert hessian[0, 0] == pytest.approx(-0.587248102, rel=1e-8)
