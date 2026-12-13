"""Neutral fixed-state and caloric comparisons with matched reference packages."""
import math
from collections import defaultdict
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R, IdealCorrelation, IdealInterval, MixingQuantity, MixingStatus, Mixture, Parameters,
    PressureActionDirection,
    PropertyObservable, Pure, ThermochemistryRecord,
)
from tests.eos.test_dipolar import _document as dipolar_document
from tests.eos.test_quadrupolar import _document as quadrupolar_document
from tests.eos.test_state import _BASIC_IDEAL, _CLAPEYRON
from tests.equilibrium.test_neutral_coexistence import CASES, CROSS, cross_model, package_rows
from tests.native_inputs import same
from tests.packets import PACKETS

FIXED = 1e-10
POLAR_CASES = {
    "C5": ("acetone",),
    "CO2": ("carbon-dioxide",),
    "CO2_N2": ("carbon-dioxide", "nitrogen"),
    "acetone_pentane": ("acetone", "n-pentane"),
    "DMSO_heptane": ("dimethyl-sulfoxide", "heptane"),
    "acetone_propanal": ("acetone", "propanal"),
}
STATE_FIELDS = {
    "rho": "molar_density", "ar": "residual_helmholtz", "Z": "compressibility_factor",
    "lnphi": "log_fugacity_coefficient",
    "isochoric_heat_capacity": "total_isochoric_heat_capacity",
    "isobaric_heat_capacity": "total_isobaric_heat_capacity",
}


def basic_ideal(n: int) -> ThermochemistryRecord:
    return ThermochemistryRecord(1e5, [[IdealInterval(100., 1000., True, True, IdealCorrelation(_BASIC_IDEAL, 1e5))]
                                         for _ in range(n)])


def neutral_model(case: str) -> Mixture | Pure:
    if case in POLAR_CASES:
        names = POLAR_CASES[case]
        if case in ("CO2", "CO2_N2"):
            parameters = Parameters.from_mapping(quadrupolar_document(names, True), components=names)
        else:
            parameters = Parameters.from_mapping(dipolar_document(names, True), components=names)
        return (Pure if len(names) == 1 else Mixture)(parameters, thermochemistry=basic_ideal(len(names)))
    if case in ("water", "ethanol"):
        return cross_model("C4" if case == "water" else "C2", (case,), thermochemistry=basic_ideal(1))
    if case == "methane_ethane":
        parameters = Parameters.from_packets(PACKETS, [("gross-2001-methane-ethane/3", ("methane", "ethane"))])
        return Mixture(parameters, thermochemistry=basic_ideal(2))
    if case == "three_liquids":
        path = CASES / "phase-stability-cutover/inputs/phase-stability-neutral-ternary.json"
        return Mixture(Parameters.from_json(path))
    return cross_model(case, thermochemistry=basic_ideal(1 if case == "C1" else 2))


def new_rows(case: str, operation: str) -> dict[str, list[dict[str, str]]]:
    family = ("polar-quadrupole" if case.startswith("CO2") else "polar-dipole" if case in POLAR_CASES
              else "phase-stability-cutover" if case == "three_liquids" else "2001-gross" if case == "methane_ethane"
              else "khudaida" if case == "water_ethanol_isobutanol" else CROSS.name)
    grouped = defaultdict(list)
    for row in package_rows(CASES / family / "results", f"neutral-{operation}"):
        if row["case"] == case:
            grouped[row["id"]].append(row)
    assert grouped, (case, operation)
    return grouped


def compare_fixed(evidence: Any, row: dict[str, str], value: float | None) -> None:
    key = f'{row["id"]}/{row["package"]}/{row["quantity"]}/{row["component"]}'
    reference = float(row["value"]) if row["value"] else None
    if row["use"] == "gate":
        assert reference is not None
        scale = 1. if row["quantity"] == "lnphi" and abs(reference) < 1e-9 else abs(reference)
        same(evidence, key, value, reference, 1e-12 * scale, FIXED)
    else:
        evidence.observe(key, model=value, reference=reference, family_limit=FIXED)


def fixed_properties(case: str, evidence: Any) -> None:
    model = neutral_model(case)
    for rows in new_rows(case, "fixed").values():
        anchor = rows[0]
        T = float(anchor["temperature_K"])
        rho = float(anchor["density_mol_m3"])
        x = tuple(map(float, anchor["x"].split()))
        state = model.state(T, rho=rho, x=x, derived_properties=True)
        for row in rows:
            quantity = row["quantity"]
            value = getattr(state, STATE_FIELDS.get(quantity, quantity))
            if row["component"]:
                value = None if value is None else value[int(row["component"])]
            compare_fixed(evidence, row, value)


@pytest.mark.parametrize("case", ("water", "ethanol", "C2", "C4", "C5", "CO2", "CO2_N2", "acetone_pentane"))
def test_neutral_fixed_properties(case: str, evidence: Any) -> None:
    fixed_properties(case, evidence)


@pytest.mark.release
def test_propane_joule_thomson_sign_change(evidence: Any) -> None:
    fixed_properties("C1", evidence)
    model = neutral_model("C1")
    signs = set()
    for T, rho in ((370., 100.), (370., 8000.), (375.5, 4700.), (300., 12000.)):
        jt = model.state(T, rho=rho, derived_properties=True).joule_thomson_coefficient
        assert jt is not None
        signs.add(math.copysign(1., jt))
        if T == 300.:
            same(evidence, "propane/Joule-Thomson/dense", jt, _CLAPEYRON[("propane", 12000., (1.,))][0][-1], 0., FIXED)
    assert signs == {-1., 1.}


@pytest.mark.parametrize("case", ("C2", "C4"))
def test_associating_excess_and_gibbs_duhem(case: str, evidence: Any) -> None:
    model = cross_model(case)  # matched ideal thermal terms cancel without a record
    for rows in new_rows(case, "excess").values():
        row = rows[0]
        T, P = float(row["temperature_K"]), float(row["pressure_Pa"])
        x = tuple(map(float, row["x"].split()))
        result = model.mixing_properties(T, P, x=x, phase="liquid", pure_phases=["liquid", "liquid"],
                                         quantities=[MixingQuantity.ExcessEnthalpy, MixingQuantity.ExcessGibbs,
                                                     MixingQuantity.ExcessVolume])
        state = result.mixture.state
        assert state is not None and state.total_enthalpy is None
        values = dict(zip(("excess_enthalpy", "excess_gibbs", "excess_volume"), result.results, strict=True))
        assert {r["quantity"] for r in rows} == set(values)
        for row in rows:
            compare_fixed(evidence, row, values[row["quantity"]].value)
        derivative = model.pressure_actions(T, P, x=x, phase="liquid", anchor=state,
            observables=[PropertyObservable.LogFugacityCoefficient], directions=[PressureActionDirection(composition=[1., -1.])])
        terms = []
        for a, b in zip(x, derivative.results, strict=True):
            assert b.action is not None, b.status
            terms.append(a*b.action)
        same(evidence, f"{case}/Gibbs-Duhem", math.fsum(terms), 0., FIXED, 0., scale=1., gas_constant_J_per_mol_K=R)


def test_ethane_saturation_reference_sides(evidence: Any) -> None:
    # Regression F1 model saturation pressure (Gross 2001 ethane, 180 K).
    model = neutral_model("methane_ethane")
    pressure = 78838.3060997493
    x = (0., 1.)
    quantities = [MixingQuantity.ExcessVolume, MixingQuantity.MixingEnthalpy, MixingQuantity.ExcessGibbs]
    own = model.mixing_properties(180., pressure, x=x, phase="liquid", pure_phases=[None, "liquid"],
                                   quantities=quantities)
    assert own.pure[0].status == MixingStatus.Absent
    assert [row.value for row in own.results] == [0., 0., 0.]
    other = model.mixing_properties(180., pressure, x=x, phase="liquid", pure_phases=[None, "vapor"],
                                     quantities=quantities)
    ref = other.pure[1]
    assert ref.status == MixingStatus.Available and ref.state is not None and ref.sibling is not None
    assert ref.state.molar_density < ref.sibling.molar_density
    assert other.mixture.state is not None
    liquid = other.mixture.state
    same(evidence, "ethane/tie/volume", other.results[0].value, liquid.molar_volume - ref.state.molar_volume, 0., FIXED)
    assert other.results[0].value is not None and other.results[0].value < 0
    assert other.results[1].value is not None and other.results[1].value < 0
    same(evidence, "ethane/tie/gibbs", other.results[2].value, 0., FIXED * R * 180., 0.)


def test_pure_reference_refusals() -> None:
    model = neutral_model("methane_ethane")
    unstable = model.mixing_properties(180., 1e5, x=(0., 1.), phase="liquid", pure_phases=[None, "vapor"],
                                        quantities=[MixingQuantity.MixingVolume])
    ref = unstable.pure[1]
    assert ref.status == MixingStatus.UnstableReference and ref.log_phi_gap is not None and ref.log_phi_gap > 0
    assert unstable.results[0].value is None
    unresolved = model.mixing_properties(310., 100., x=(0., 1.), phase="vapor", pure_phases=[None, "liquid"],
                                          quantities=[MixingQuantity.ExcessGibbs])
    assert unresolved.pure[1].status == MixingStatus.BranchUnavailable
    assert unresolved.pure[1].state is not None and unresolved.results[0].value is None


def test_occupied_ions_lack_pure_references() -> None:
    from tests.eos.test_state_arrays import model_for

    refusal = model_for("salt").mixing_properties(298.15, 1e5, x=(.98, .01, .01), phase="liquid",
                                                   pure_phases=["liquid", None, None],
                                                   quantities=[MixingQuantity.ExcessVolume])
    assert refusal.pure[1].status == refusal.pure[2].status == MixingStatus.ChargedSpecies
    assert refusal.results[0].value is None
