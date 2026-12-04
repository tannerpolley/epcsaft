import csv
import json
import math

import pytest

from model import B, C, GAS, H, HERE, LI, OH, eq, case
from study import study


def test_parameter_source_references_resolve():
    def source_ids(node):
        if isinstance(node, dict):
            if "source_id" in node:
                yield node["source_id"]
            for value in node.values():
                yield from source_ids(value)
        elif isinstance(node, list):
            for value in node:
                yield from source_ids(value)

    packet = json.loads((HERE / "parameters.json").read_text())
    declared = {entry["source_id"] for entry in packet.pop("sources")}
    assert not (unresolved := set(source_ids(packet)) - declared), sorted(unresolved)


def test_formal_carbonate_replay():
    with (HERE / "wang.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 29
    for row in rows:
        model, problem = case(
            float(row["temperature_k"]),
            float(row["pressure_pa"]),
            reactive=False,
            carbonate=0.65,
            nacl=float(row["nacl_mol_kg"]),
        )
        result = eq.solve_equilibrium(model, problem)
        assert result.success and result.solid_amounts[0] > 0, result.message
        water, lithium = result.mole_fractions[:2]
        molality = lithium / (2 * water * model.parameters.molar_masses[0])
        assert abs(molality - float(row["li2co3_prediction_mol_kg"])) * 73.89 < 0.001


@pytest.mark.parametrize(("t", "bar", "salt"), [(20, 5, 0), (90, 1, 0), (25, 5, 0.1)])
def test_reactive_flash(t, bar, salt):
    model, problem = case(t + 273.15, bar * 1e5, nacl=salt, kcl=salt)
    result = eq.solve_equilibrium(model, problem)
    assert result.success and min(result.amounts) > 0 and result.solid_amounts[0] > 0, (
        result.message
    )
    amounts = {
        i: x * result.amounts[0]
        for i, x in zip(model.component_ids, result.phase_mole_fractions(0))
    }
    assert amounts[LI] + 2 * result.solid_amounts[0] == pytest.approx(4.0)
    total_carbon = sum(amounts[i] for i in (GAS, B, C)) + result.solid_amounts[0]
    gas_c = (
        result.phase_mole_fractions(1)[model.component_ids.index(GAS)]
        * result.amounts[1]
    )
    assert total_carbon + gas_c == pytest.approx(5.0)
    assert amounts[B] > amounts[C] and amounts[H] > 0 and amounts[OH] > 0
    checks = eq.compile_problem(model, problem).jacobian_difference(
        result.coordinates, 1e-6, 1e-6, 10.0
    )
    assert checks and all(c.status == "passed" for c in checks)


def test_pressure_holdout():
    result = study()
    assert result["k_standard_error"] > 0 and math.isfinite(result["k_standard_error"])
    assert (
        result["fitted"][1]["aard_triplicate_pct"]
        < result["baseline"][1]["aard_triplicate_pct"]
    )


def test_extended_temperature_standard_state():
    # At overlapping T the original Edwards raw-x law and A7 molality conversion
    # must agree at the precision of the reported cold loading.
    concentrations = []
    for extended in (False, True):
        model, problem = case(
            295.0, 395000.0, dry_gas=True, extended_temperature=extended
        )
        r = eq.solve_equilibrium(model, problem)
        assert r.success
        concentrations.append(
            r.molar_densities[0] * r.phase_mole_fractions(0)[1] * 0.036945
        )
    assert abs(concentrations[0] - concentrations[1]) < 0.001
