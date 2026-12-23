"""The ASL property record: fitted parameters write back into their start document, and every thermochemistry form
exports. The callback equals the native pressure actions bitwise (value, T/P gradient and Hessian) at 300 K, 1e6 Pa.
Charged records (Held 2008 Debye-Hueckel, Figiel 2025 Born) at 298.15 K and 1e5 Pa: values equal the direct Engine,
derivatives along charge-neutral directions match central differences (verification only), non-electroneutral weights
are refused, and an IDAES mixer closes its energy balance through Ipopt. Gross-Sadowski 2001 methane/ethane with k_ij and
methane eps/k active: parameter columns equal the direct Engine, match central differences, and an IDAES estimate
recovers shifted parameters through Ipopt."""
from __future__ import annotations

import json
import math
import os
import warnings
from functools import cache
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Callable, Iterable, cast

import numpy as np
import pytest
from pyomo.environ import ConcreteModel, Constraint, ExternalFunction, value  # type: ignore[import-untyped]

from epcsaft import (
    ActiveParameter, IdealCorrelation, IdealDIPPR107, IdealInterval, IdealNASA7, IdealNASA9, IdealPolynomial,
    IdealShomate, Mixture, Parameters, Pure, ThermochemistryRecord,
)
from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R
from epcsaft import IdealOscillatorSum, IdealScaledPolynomial, OsmoticPressureStatus, State, _core, regression
from epcsaft.parameters import document_mapping
from epcsaft.eos import (
    DensityBranch, ParameterActionDirection, ParameterError, ParameterFamily, PressureActionDirection, PropertyObservable,
    ionic_reference_asl_record, property_asl_record,
)
from epcsaft.equilibrium import solve_equilibrium
from epcsaft.idaes import PropertyExternalFunction, asl_library, property_configuration
from tests.equilibrium import test_cross_association_declarations as cross_association
from tests.native_inputs import (
    HALITE_PARAMETERS, WATER_MOLAR_MASS, halite_in_water, held, held_parameters, p3_forms, record, same,
)
from tests.packets import parameters_json
from tests.regression.test_temperature_laws import _document

SELECTIONS = Path(__file__).resolve().parents[3] / "engine/tests/cases/dielectric-alternatives/inputs/selections"
BRINE = ("water", "sodium-cation", "chloride-anion")


def test_ionic_reference_asl_closed_derivatives(evidence: Any) -> None:
    model = held()
    x, ions, formula = (1.0, 0.0, 0.0), BRINE[1:], (1, 1)
    text = ionic_reference_asl_record(model, solvent_fractions=x, ions=ions, stoichiometry=formula)
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_ionic_reference")
    t, p = 298.15, 1e5

    def closed(dt: float, dp: float) -> Any:
        return np.array(model.reference(t + dt, p + dp, solvent_fractions=x, ions=ions,
                                        stoichiometry=formula).log_fugacity)

    center = closed(0, 0)
    analytic = []
    for i, expected in enumerate((4.128834398840324, 3.26426928359555)):
        v, g, h = callback.evaluate_fgh([t, p, text, str(i)], fgh=2)
        same(evidence, f"asl-ionic-reference-{i}-native", v, center[i], atol=0, rtol=1e-10)
        same(evidence, f"asl-ionic-reference-{i}-held", v, expected, atol=0, rtol=1e-10)
        analytic.append((*g[:2], *h[:3]))

    differences = []
    for dt, dp in ((2.0, 8000.0), (1.0, 4000.0), (0.5, 2000.0)):
        th, tl = closed(dt, 0), closed(-dt, 0)
        ph, pl = closed(0, dp), closed(0, -dp)
        hh, hl, lh, ll = (closed(s * dt, r * dp) for s, r in ((1, 1), (1, -1), (-1, 1), (-1, -1)))
        differences.append(np.array(((th - tl) / (2 * dt), (ph - pl) / (2 * dp),
                                     (th - 2 * center + tl) / dt**2, (hh - hl - lh + ll) / (4 * dt * dp),
                                     (ph - 2 * center + pl) / dp**2)).T)
    coarse, medium, fine = differences
    columns = ("T", "P", "TT", "TP", "PP")
    for i, ion in enumerate(ions):
        for j, column in enumerate(columns):
            evidence.observe(f"asl-ionic-reference-{ion}-{column}", exact=analytic[i][j],
                             centered=[float(row[i, j]) for row in differences])
    # Centered stencils have O(h²) truncation error. Compare the exact columns against the fine stencil's
    # error estimated by step-halving, and check that the step changes contract before using that estimate.
    assert np.all(np.abs(fine - medium) < np.abs(medium - coarse))
    for i, ion in enumerate(ions):
        for j, column in enumerate(columns):
            same(evidence, f"asl-ionic-reference-{ion}-{column}-fine", analytic[i][j], fine[i, j],
                 atol=abs(fine[i, j] - medium[i, j]) / 2, rtol=0)


def test_ionic_reference_asl_uses_constructed_parameters(evidence: Any) -> None:
    model = held()
    model.parameters = held_parameters(("component/water/dispersion_energy_over_k", 10.0))
    t, p = 298.15, 1e5
    x, ions, formula = (1.0, 0.0, 0.0), BRINE[1:], (1, 1)
    ref = model.reference(t, p, solvent_fractions=x, ions=ions, stoichiometry=formula)
    text = ionic_reference_asl_record(model, solvent_fractions=x, ions=ions, stoichiometry=formula)
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_ionic_reference")
    v, _, _ = callback.evaluate_fgh([t, p, text, "0"], fgh=0)
    same(evidence, "asl-ionic-reference-constructed-parameters", v, ref.log_fugacity[0], atol=0, rtol=1e-10)


def test_ionic_reference_asl_mixed_solvent_and_charged_refusal(evidence: Any) -> None:
    components = (*BRINE, "ethanol")
    model = Mixture(Parameters.from_json(parameters_json("figiel-2025-reference-electrolytes", 4), components=components))
    x = (0.8, 0.0, 0.0, 0.2)
    ions = ("chloride-anion", "sodium-cation")
    text = ionic_reference_asl_record(model, solvent_fractions=x, ions=ions, stoichiometry=(1, 1))
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_ionic_reference")
    ref = model.reference(298.15, 1e5, solvent_fractions=x, ions=ions, stoichiometry=(1, 1))
    for i, expected in enumerate(ref.log_fugacity):
        v, g, h = callback.evaluate_fgh([298.15, 1e5, text, str(i)], fgh=2)
        same(evidence, f"asl-ionic-reference-mixed-{i}", v, expected, atol=0, rtol=1e-10)
        assert np.isfinite((*g[:2], *h[:3])).all()

    charged = (0.5, 0.125, 0.125, 0.25)
    with pytest.raises(_core.IonicReferenceBackground, match="requires an ion-free solvent"):
        ionic_reference_asl_record(model, solvent_fractions=charged, ions=ions, stoichiometry=(1, 1))

    # The reader must also reject a net-neutral charged background in a record produced outside Python.
    field = "17:solvent_fractions,1:4,"
    prefix, suffix = text.split(field, 1)
    bad_text = prefix + field + "6:0x1p-1,6:0x1p-3,6:0x1p-3,6:0x1p-2," + suffix.split(",", 4)[4]
    with pytest.raises(RuntimeError, match="IonicReferenceBackground"):
        callback.evaluate_fgh([298.15, 1e5, bad_text, "0"], fgh=2)


def entries(document: _core.ParameterDocument) -> list[tuple[Any, ...]]:
    return [(e.identity, e.field, list(e.index), e.magnitude.hex(), e.unit) for e in document.entries]


def changed(document: _core.ParameterDocument, values: dict[str, float]) -> _core.ParameterDocument:
    items = document.entries
    for item in items:
        item.magnitude = values.get(item.identity, item.magnitude)
    document.entries = items
    return document


def assert_callback_equals_native(model: Pure) -> None:
    library = str(asl_library())
    callback, text = ExternalFunction(library=library, function="epcsaft_pressure_property"), property_asl_record(model)
    observables = [PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient]
    t, p = PressureActionDirection(1.0, 0.0, [0.0]), PressureActionDirection(0.0, 1.0, [0.0])
    for phase, name in enumerate(("liquid", "vapor")):
        first, second = ([model.pressure_actions(300.0, 1.0e6, phase=name, observables=observables, directions=d)
                          for d in group] for group in (([t], [p]), ([t, t], [t, p], [p, p])))
        native = [[first[0].molar_density, *(b.density_action[0] for b in first), *(b.density_mixed_action for b in second)]]
        native += [[first[0].results[k].value, *(b.results[k].action for b in first + second)] for k in (0, 1)]
        for row in range(3):
            value, gradient, hessian = callback.evaluate_fgh([300.0, 1.0e6, 1.0, text, str(row), str(phase)], fgh=2)
            assert [float(v).hex() for v in (value, *gradient[:2], *hessian[:3])] == [None if v is None else v.hex() for v in native[row]]


def test_fitted_propane_exports() -> None:
    """F1: changed propane segment count, diameter and dispersion energy (a controlled fit result on the Gross 2001
    document) write back and export bitwise."""
    start = Parameters.from_json(parameters_json("gross-2001-propane", 3), components=["propane"])
    values = (2.1, 3.65, 210.5)
    target = changed(cast(_core.ParameterDocument, Parameters.from_json(parameters_json("gross-2001-propane", 3),
                                                                        components=["propane"])._document),
                     dict(zip(("component/propane/segment_count", "component/propane/segment_diameter",
                               "component/propane/dispersion_energy_over_k"), values, strict=True)))
    fitted = regression.fitted_parameters(start, cast(regression.FitResult, SimpleNamespace(parameters=_core.build_parameters(target))))
    assert isinstance(fitted._document, _core.ParameterDocument) and isinstance(start._document, _core.ParameterDocument)
    fields = ("segment_count", "sigma_constant", "dispersion_energy_over_k")
    written = {e.field: e.magnitude.hex() for e in fitted._document.entries if e.field in fields}
    assert written == {field: value.hex() for field, value in zip(fields, values, strict=True)}
    assert [e for e in entries(fitted._document) if e[1] not in fields] == [e for e in entries(start._document) if e[1] not in fields]
    assert_callback_equals_native(Pure(fitted, thermochemistry=record(p3_forms()["nasa9"], upper=450.0)))


def test_write_back_across_families() -> None:
    """F1b: water-first Born selections and a temperature-law document round-trip, changed values rebuild bitwise, and
    a slot with no entry is refused."""
    def load(name: str) -> _core.ParameterDocument:
        parameters = Parameters.from_mapping(_document()) if name == "law" else Parameters.from_json(SELECTIONS / f"{name}.json", components=BRINE)
        return cast(_core.ParameterDocument, parameters._document)

    suppression = {"pair/sodium-cation/water/k_ij": -0.25, "association/water/a/water/b/energy_over_k": 2400.3,
                   "model/relative_permittivity/ionic_region_relative_permittivity": 9.5,
                   "model/relative_permittivity/ion_fraction_suppression_coefficient": 6.5}
    # 0.4884 L/mol does not survive a unit round trip, so an unfitted entry must not be rewritten; a fitted 0.302 L/mol
    # rebuilds only through value / 1e-3, not value * 1e3.
    volume = "component/water/dielectric_volume"
    # A law term's index is its law and power, not a slot; its fitted a0 and a1 must reach their own entries.
    law = {"manufactured/k01/a0": -0.061, "manufactured/k01/a1": 1.7e-4, "manufactured/k01/s": 12.5}
    for name, base, values in (("ion-fraction-suppression", {}, suppression), ("density-temperature", {volume: 0.4884}, {volume: 0.302}),
                               ("law", {}, law)):
        document, target = changed(load(name), base), changed(load(name), values)
        assert entries(_core.fitted_document(document, _core.build_parameters(document))) == entries(document)
        written = _core.fitted_document(document, _core.build_parameters(target))
        assert entries(_core.fitted_document(target, _core.build_parameters(written))) == entries(target)
        assert [e for e in entries(written) if e[1] != "dielectric_volume"] == [e for e in entries(target) if e[1] != "dielectric_volume"]

    # A coefficient may carry its law's identity; only the coefficient entry is written back, never the law declaration.
    def collided(a1: float) -> _core.ParameterDocument:
        document = load("law")
        items = document.entries
        for item in items:
            if item.identity == "manufactured/k01/a1":
                item.identity, item.magnitude = "manufactured/k01", a1
        document.entries = items
        return document
    target = collided(1.7e-4)
    assert entries(_core.fitted_document(collided(1e-4), _core.build_parameters(target))) == entries(target)

    target = changed(load("ion-fraction-suppression"), suppression)
    lij = _core.ParameterEntry()
    lij.identity, lij.field, lij.index, lij.magnitude, lij.unit = "pair/sodium-cation/water/l_ij", "l_ij", [1, 0], 0.01, "dimensionless"
    target.entries = [*target.entries, lij]
    refusal = "fitted l_ij slot 1 has no document entry"
    with pytest.raises(ValueError, match=refusal):
        _core.fitted_document(load("ion-fraction-suppression"), _core.build_parameters(target))
    start = Parameters.from_json(SELECTIONS / "ion-fraction-suppression.json", components=BRINE)
    fit = cast(regression.FitResult, SimpleNamespace(parameters=_core.build_parameters(target)))
    fitted = regression.fitted_parameters(start, fit)
    fitted_again = regression.fitted_parameters(fitted, fit)
    with pytest.raises(ValueError, match="the start document cannot represent the fit: " + refusal):
        document_mapping(fitted_again)
    model = Mixture(fitted)
    assert model.state(298.15, P=1.0e5, x={"water": 0.98, "sodium-cation": 0.01, "chloride-anion": 0.01}, phase="liquid").pressure > 0.0
    with pytest.raises(ValueError, match="ASL record: the start document cannot represent the fit: " + refusal):
        property_asl_record(model)


@pytest.mark.parametrize("form", [
    IdealPolynomial([70.1, 0.113, -2.31e-4, 1.72e-7], 298.0, 1234.5, 271.3),
    IdealShomate([-4.22, 306.3, -158.6, 32.15, 0.0875, -114.2, 169.3, -104.7], -104680.0),
    IdealNASA7([0.9335, 0.02642, 6.106e-6, -2.198e-8, 9.515e-12, -13958.5, 19.2017]),
    IdealNASA9([-243314.4, 4656.27, -29.3947, 0.118895, -1.37631e-4, 8.81482e-8, -2.34299e-11, -35403.35, 184.175]),
    IdealDIPPR107([59.192, 176.56, 1626.5, 95.23, 726.2], 300.5, 2345.6, 270.1),
    IdealOscillatorSum([8.314462618, 4.0, 31.94, 800., 29.98, 2382.], 298.15, 2345.6, 270.1),
    IdealScaledPolynomial([4*R, 21.5*R, 1068.68, .0977518, -16.3067, 26.2524, -12.6785], 400., 1234.5, 161.2),
], ids=["polynomial", "shomate", "nasa7", "nasa9", "dippr107", "planck-einstein", "wilhoit-rmg"])
def test_every_thermochemistry_form_exports(form: Any) -> None:
    """F2: every coefficient and anchor nonzero and distinct, so a dropped or permuted slot changes the callback."""
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=["propane"]),
                 thermochemistry=record(form, upper=450.0))
    assert all((model.state(T, P=1.0e3, phase="vapor").ideal_isobaric_heat_capacity or 0.0) > 0.0 for T in (250.0, 350.0, 450.0))
    assert_callback_equals_native(model)


@pytest.mark.parametrize("cls,coeffs", [
    (IdealOscillatorSum, [8., 4., 2., 800.]),
    (IdealScaledPolynomial, [32., 100., 400., .5, .3, .2, .1]),
])
def test_thermal_coefficient_change_at_fixed_species(cls: Any, coeffs: list[float]) -> None:
    params = Parameters.from_json(parameters_json("gross-2001-propane", 3), components=["propane"])
    form = cls(coeffs, 275., 100., 25.)
    original = Pure(params, thermochemistry=record(form))
    changed = Pure(params, thermochemistry=record(cls([*coeffs[:-1], 2*coeffs[-1]], 275., 100., 25.)))
    values = []
    for model in (original, changed, original):
        text = property_asl_record(model)
        value = property_fgh(text, [300., 1e6, 1.], 1, 0)[0]
        batch = model.pressure_actions(300., 1e6, phase="liquid", directions=[PressureActionDirection()],
                                       observables=[PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient])
        assert value == batch.results[0].value
        values.append(value)
    assert values[0] == values[2] != values[1]
    # Endpoint ownership survives ASL export: T = 250 K is admitted only when lower_inclusive is True.
    closed_interval = IdealInterval(250., 450., True, True, IdealCorrelation(form, 1e5))
    open_interval = IdealInterval(250., 450., False, True, IdealCorrelation(form, 1e5))
    closed_model = Pure(params, thermochemistry=ThermochemistryRecord(1e5, [[closed_interval]]))
    open_model = Pure(params, thermochemistry=ThermochemistryRecord(1e5, [[open_interval]]))
    closed_value = property_fgh(property_asl_record(closed_model), [250., 1e6, 1.], 1, 0)[0]
    native_closed = closed_model.pressure_actions(250., 1e6, phase="liquid", directions=[PressureActionDirection()],
                                                  observables=[PropertyObservable.TotalEnthalpy]).results[0].value
    assert closed_value == native_closed
    with pytest.raises(RuntimeError, match="epcsaft_property:"):
        property_fgh(property_asl_record(open_model), [250., 1e6, 1.], 1, 0)
    # Entropy anchor and source pressure enter the ASL record distinctly (each isolated).
    shifted = cls(coeffs, 275., 100., 125.)
    assert property_asl_record(Pure(params, thermochemistry=record(shifted))) != property_asl_record(original)
    p2_interval = IdealInterval(250., 450., True, True, IdealCorrelation(form, 2e5))
    assert property_asl_record(Pure(params, thermochemistry=ThermochemistryRecord(1e5, [[p2_interval]]))) != property_asl_record(closed_model)


CHARGED = {"NaCl": (("held-cameretti-sadowski-2008", 3), BRINE, [0.96, 0.02, 0.02], [0.0, 1.0, 1.0]),
           "MgCl2": (("held-cameretti-sadowski-2008", 3), ("water", "magnesium-cation", "chloride-anion"), [0.97, 0.01, 0.02], [0.0, 1.0, 2.0]),
           "Born": (("figiel-2025-chloride-activity-refit", 2), BRINE, [0.96, 0.02, 0.02], [0.0, 1.0, 1.0])}


def charged(name: str) -> Mixture:
    """A numerical identity thermochemistry record (cp 30 J/(mol K)); no physical ion enthalpy is claimed."""
    form = IdealPolynomial([30.0, 0.0], 300.0, 1000.0, 50.0)
    return Mixture(Parameters.from_json(parameters_json(*CHARGED[name][0]), components=CHARGED[name][1]), thermochemistry=record(form, form, form))


def aqueous_package(model: Mixture, **declared: Any) -> Any:
    from idaes.core import FlowsheetBlock  # type: ignore[import-untyped]
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
    from epcsaft.idaes import property_configuration
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(model, phases=("liquid",), temperature_ref=298.15, pressure_ref=1.0e5,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (273.15, 298.15, 373.15), "pressure": (5e4, 1e5, 1e6)}, **declared))
    return m


def property_fgh(text: str, q: Any, row: int, fgh: int, phase: str = "liquid") -> tuple[float, Any, Any]:
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    v, g, h = callback.evaluate_fgh([*q, text, str(row), "0" if phase == "liquid" else "1"], fgh=fgh)
    n = len(q)
    hessian = np.array([[h[min(i, j) + max(i, j) * (max(i, j) + 1) // 2] for j in range(n)] for i in range(n)]) if fgh == 2 else None
    return float(v), np.array(g[:n]) if fgh else None, hessian


def test_property_callback_preserves_association_volume_scale() -> None:
    document = cross_association.document([cross_association.NONE])
    family = next(r for r in document["model_families"] if r["kind"] == "association")
    T, P, x = 351.0, 1.0e5, [0.8, 0.2]
    ideal = IdealPolynomial([30.0, 0.0], 300.0, 0.0, 0.0)
    thermo = record(ideal, ideal, upper=400.0)
    values = []
    for scale in (None, "sigma-cubed", "diameter-cubed"):
        if scale is not None:
            family["association_volume_scale"] = scale
        model = Mixture(Parameters.from_mapping(document, components=["ethanol", "water"]), thermochemistry=thermo)
        batch = model.pressure_actions(T, P, x=x, phase="liquid",
                                       directions=[PressureActionDirection(0.0, 0.0, [0.0, 0.0])],
                                       observables=[PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient])
        direct = [cast(float, batch.molar_density), *(cast(float, r.value) for r in batch.results)]
        text = property_asl_record(model)
        callback = [property_fgh(text, [T, P, *x], row, 0)[0] for row in range(len(direct))]
        assert [v.hex() for v in callback] == [v.hex() for v in direct], scale
        values.append(callback)
    legacy, sigma, diameter = values
    assert legacy == sigma
    assert all(d != pytest.approx(s, rel=1e-12, abs=1e-12) for d, s in zip(diameter, sigma, strict=True))


def test_property_callback_admits_maximum_real_argument_count() -> None:
    text = property_asl_record(charged("NaCl"))
    q = [298.15, 1.0e5, *CHARGED["NaCl"][2]]
    # 2 state coordinates + 64 component weights + 64 active parameters must reach record validation.
    with pytest.raises(RuntimeError, match="argument count differs"):
        property_fgh(text, q + [0.0] * (130 - len(q)), 0, 0)
    with pytest.raises(RuntimeError, match="property callback requires real arguments and three strings"):
        property_fgh(text, q + [0.0] * (131 - len(q)), 0, 0)


@pytest.mark.parametrize("name", CHARGED)
def test_charged_values_equal_engine(name: str) -> None:
    """F1: every row at every order, and the IDAES aqueous block (record order, not component_list order), equal the
    direct Engine bitwise."""
    from epcsaft.idaes import PressureProperties
    model, w = charged(name), CHARGED[name][2]
    batch = model.pressure_actions(298.15, 1.0e5, x=w, phase="liquid", directions=[PressureActionDirection(0.0, 0.0, [0.0] * 3)],
                                   observables=[PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient])
    direct = [cast(float, batch.molar_density), *(cast(float, r.value) for r in batch.results)]
    text = property_asl_record(model)
    assert [[property_fgh(text, [298.15, 1.0e5, *w], row, fgh)[0].hex() for fgh in (0, 1, 2)] for row in range(5)] == [[v.hex()] * 3 for v in direct]
    m = aqueous_package(model)
    m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.temperature.fix(298.15)
    sb.pressure.fix(1.0e5)
    for j, v in zip(model.component_ids, w, strict=True):
        sb.mole_frac_phase_comp["liquid", j].set_value(v)
    x = {j: sb.mole_frac_phase_comp["liquid", j] for j in model.component_ids}
    got = [value(sb.dens_mol_phase["liquid"]), value(sb.enth_mol_phase["liquid"]),
           *(value(PressureProperties._at(sb, "liquid", 2 + k, sb.temperature, sb.pressure, x, True)) for k in range(3))]
    assert [v.hex() for v in got] == [v.hex() for v in direct]


@pytest.mark.parametrize("name", CHARGED)
def test_charged_derivatives_match_central_differences(name: str) -> None:
    """F2, verification only: |D - A| <= tau |A| + 10 eps (|f+| + |f-|) / 2h along T, P, water and salt; tau 1e-6 for
    the gradient, 1e-5 for the Hessian from differences of the gradient. A mixed (composition, P) entry is differenced
    along its composition direction: a 10 Pa difference of a composition gradient is roundoff-limited."""
    model, w, salt = charged(name), CHARGED[name][2], CHARGED[name][3]
    text, q = property_asl_record(model), np.array([298.15, 1.0e5, *w])
    directions = {"T": (np.eye(5)[0], 1e-3), "P": (np.eye(5)[1], 10.0), "water": (np.eye(5)[2], 1e-5), "salt": (np.array([0, 0, *salt]), 1e-5)}
    eps = float(np.finfo(float).eps)
    for row in range(5):
        _, gradient, hessian = property_fgh(text, q, row, 2)
        for b, (d, h) in directions.items():
            plus, minus = property_fgh(text, q + h * d, row, 1), property_fgh(text, q - h * d, row, 1)
            pairs = [(gradient @ d, plus[0], minus[0], 1e-6)]
            pairs += [(a @ hessian @ d, a @ plus[1], a @ minus[1], 1e-5) for k, (a, _) in directions.items() if b != "P" or k == "P"]
            for exact, fp, fm, tau in pairs:
                assert abs((fp - fm) / (2 * h) - exact) <= tau * abs(exact) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (row, b)


def test_held_zero_salt_actions_and_refusal_recovery(evidence: Any) -> None:
    t, p = 298.15, 1e5
    form = p3_forms()["polynomial"]
    model = held(thermochemistry=record(form, form, form))
    text = property_asl_record(model)
    q, salt = np.array([t, p, 1.0, 0.0, 0.0]), np.array([0, 0, 0, 1, 1])
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    fixed_salt = [False, False, True, True, True, False, False, False]
    obs = [PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient]
    dt = PressureActionDirection(1.0, 0.0, [0.0] * 3)
    dp = PressureActionDirection(0.0, 1.0, [0.0] * 3)
    ds = PressureActionDirection(0.0, 0.0, [-2.0, 1.0, 1.0])

    def native(directions: list[PressureActionDirection], anchor: float | None = None) -> Any:
        return model._model.pressure_actions(t, p, [1.0, 0.0, 0.0], DensityBranch.Liquid, obs, directions, anchor)

    first = native([dt])
    anchor = first.molar_density

    def actions(batch: Any, mixed: bool = False) -> Any:
        density = batch.density_mixed_action if mixed else batch.density_action[0]
        return np.array([density, *(item.action for item in batch.results)], dtype=float)

    def masked(point: Any, order: int) -> Any:
        rows = [callback._evaluate([*point, text, str(row), "0"], fixed_salt, order) for row in range(5)]
        return np.array([[v, *g[:2], *(h[:3] if order == 2 else [])] for v, g, h in rows])

    direct = np.column_stack((
        [anchor, *(item.value for item in first.results)],
        actions(first), actions(native([dp], anchor)),
        *(actions(native(pair, anchor), mixed=True) for pair in ([dt, dt], [dt, dp], [dp, dp])),
    ))
    before = masked(q, 2)
    assert np.isfinite(before).all() and before.tobytes() == direct.tobytes()
    first_salt = actions(native([ds], anchor))[:3]
    expected = np.column_stack((first_salt, actions(native([dt, ds], anchor), mixed=True)[:3],
                                actions(native([dp, ds], anchor), mixed=True)[:3]))
    for row in range(3):
        value, gradient, _ = property_fgh(text, q, row, 1)
        assert float(gradient @ salt).hex() == float(first_salt[row]).hex()
        with pytest.raises(RuntimeError, match=r"support_insertion:5:"):
            property_fgh(text, q, row, 2)
        recovered, recovered_gradient, _ = property_fgh(text, q, row, 1)
        assert recovered.hex() == value.hex() and recovered_gradient.tobytes() == gradient.tobytes()
    for row in (3, 4):
        with pytest.raises(RuntimeError, match=rf"support_insertion:5:{row}"):
            property_fgh(text, q, row, 1)
    after = masked(q, 2)
    assert after.tobytes() == direct.tobytes()

    # The one-sided stencils of f, f_T and f_P have a leading O(sqrt(h)) error.
    steps = (6.25e-6, 1.5625e-6, 3.90625e-7)
    differences = np.array([(masked(q + h * salt, 1)[:3] - before[:3, :3]) / h for h in steps])
    errors = abs(differences - expected)
    ratios = errors[:-1] / errors[1:]
    evidence.observe("asl-held-first-and-tangent-salt", exact=expected.tolist(), steps=steps,
                     differences=differences.tolist(), error_ratios=ratios.tolist())
    assert np.isfinite(ratios).all() and np.all((1.7 < ratios) & (ratios < 2.2))

    # Screened limits: ion slope ~ -C/sqrt(h), ion curvature ~ C/(2*h**1.5).
    # Neutral density and solvent fugacity curvature grow more slowly, as 1/sqrt(h).
    scaled = []
    for h in steps[1:]:
        _, g_na, h_na = property_fgh(text, q + h * salt, 3, 2)
        _, g_cl, h_cl = property_fgh(text, q + h * salt, 4, 2)
        _, _, h_rho = property_fgh(text, q + h * salt, 0, 2)
        _, _, h_water = property_fgh(text, q + h * salt, 2, 2)
        scaled.append(np.array([g_na @ salt, g_cl @ salt, h * (salt @ h_na @ salt),
                                h * (salt @ h_cl @ salt), salt @ h_rho @ salt, salt @ h_water @ salt]) * np.sqrt(h))
    evidence.observe("asl-held-screening-singularities", steps=steps[1:], scaled=[v.tolist() for v in scaled])
    assert np.isfinite(scaled).all() and np.all(scaled[-1][:2] < 0.0) and np.all(scaled[-1][2:] > 0.0)
    # The remaining O(sqrt(h)) correction at these steps is a few percent.
    np.testing.assert_allclose(scaled[0], scaled[1], rtol=0.03, atol=0.0)
    np.testing.assert_allclose(scaled[1][:2], -2.0 * scaled[1][2:4], rtol=0.02, atol=0.0)


def test_born_insertion_enthalpy_mixed_parameter(evidence: Any) -> None:
    # The Held strategy-2 packet has no Born term. The Figiel packet isolates it
    # by varying a parameter used only for Born charging.
    form = p3_forms()["polynomial"]
    family = ParameterFamily.BornDiameter
    model = Mixture(charged("Born").parameters, active_parameters=[ActiveParameter(family, (1,))],
                    thermochemistry=record(form, form, form))
    t, p, x = 298.15, 1e5, [1.0, 0.0, 0.0]
    salt = PressureActionDirection(0.0, 0.0, [-2.0, 1.0, 1.0])
    diameter = PressureActionDirection(0.0, 0.0, [0.0] * 3, [ParameterActionDirection(family, [1], 1.0)])
    exact = model.pressure_actions(t, p, x=x, phase="liquid", observables=[PropertyObservable.TotalEnthalpy],
                                   directions=[salt, diameter]).results[0].action
    text = property_asl_record(model)
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")

    def born_gradient(h: float) -> float:
        _, g, _ = callback._evaluate([t, p, 1.0 - 2.0 * h, h, h, *model.active_parameter_values, text, "1", "0"],
                                     [True] * 5 + [False] * 4, 1)
        return float(g[5])

    center = born_gradient(0.0)
    assert center == 0.0 and exact is not None and exact != 0.0
    steps = (4e-5, 2e-5, 1e-5)
    differences = np.array([(born_gradient(h) - center) / h for h in steps])
    evidence.observe("asl-born-enthalpy-dsalt-ddiameter", exact=exact, steps=steps, differences=differences.tolist())
    # Cancel the leading O(h) one-sided error, then use the change between
    # successive extrapolations as the error bound.
    assert np.isfinite(differences).all()
    coarse, fine = 2.0 * differences[1:] - differences[:-1]
    assert abs(fine - exact) <= abs(coarse - fine)


@pytest.mark.parametrize("family", (ParameterFamily.BornDiameter, ParameterFamily.DebyeHuckelDiameter, ParameterFamily.SigmaConstant))
def test_figiel_ion_fugacity_mixed_diameter_salt(family: ParameterFamily, evidence: Any) -> None:
    parameters = charged("Born").parameters
    if family == ParameterFamily.SigmaConstant:
        # Use the same parameters in a manufactured MSA variant to exercise its separate screening limit.
        document = document_mapping(parameters)
        for item in cast(list[dict[str, Any]], document["model_families"]):
            if item["kind"] == "electrolyte":
                item["choice"] = "msa-born"
        parameters = Parameters.from_mapping(document, components=BRINE)
    model = Mixture(parameters, active_parameters=[ActiveParameter(family, (1,))])
    salt = PressureActionDirection(0.0, 0.0, [-2.0, 1.0, 1.0])
    diameter = PressureActionDirection(0.0, 0.0, [0.0] * 3, [ParameterActionDirection(family, [1], 1.0)])
    status = _core.PropertyActionStatus

    def sodium(h: float, *directions: PressureActionDirection) -> Any:
        return model.pressure_actions(298.15, 1e5, x=[1.0 - 2.0 * h, h, h], phase="liquid",
                                      observables=[PropertyObservable.LogFugacityCoefficient],
                                      directions=list(directions)).results[1]

    for directions in ((salt,), (salt, salt)):
        refused = sodium(0.0, *directions)
        assert refused.status == status.IonicInsertion and refused.action is None and np.isfinite(refused.value)
    mixed = sodium(0.0, diameter, salt)
    assert mixed.status == status.Available and np.isfinite(mixed.action)
    reverse = sodium(0.0, salt, diameter)
    assert reverse.status == status.Available
    assert reverse.action == pytest.approx(mixed.action, rel=1e-10)
    steps = (1e-4, 1e-5, 1e-6)
    center = sodium(0.0, diameter).action
    differences = np.array([(sodium(h, diameter).action - center) / h for h in steps])
    errors = abs(differences - mixed.action)
    evidence.observe(f"figiel-ion-fugacity-{family}-salt", exact=mixed.action, steps=steps,
                     differences=differences.tolist())
    assert np.all(errors[1:] < errors[:-1])
    # After a tenfold step reduction, the fine O(sqrt(h)) error is about 0.46 of the stencil change.
    assert errors[-1] < 0.6 * abs(differences[-1] - differences[-2])
    if family == ParameterFamily.BornDiameter:
        assert mixed.action == pytest.approx(-2.34120503, abs=1e-7)


def test_held_ion_free_mixed_observables(evidence: Any) -> None:
    form = p3_forms()["polynomial"]
    model = held(thermochemistry=record(form, form, form))
    observables = list(cast(Iterable[PropertyObservable], PropertyObservable))
    salt = PressureActionDirection(0.0, 0.0, [-2.0, 1.0, 1.0])
    temperature = PressureActionDirection(1.0, 0.0, [0.0] * 3)
    pressure = PressureActionDirection(0.0, 1.0, [0.0] * 3)
    status = _core.PropertyActionStatus

    def actions(h: float, *directions: PressureActionDirection) -> Any:
        return model.pressure_actions(298.15, 1e5, x=[1.0 - 2.0 * h, h, h], phase="liquid",
                                      observables=observables, directions=list(directions)).results

    entropy = (PropertyObservable.IdealEntropy, PropertyObservable.TotalEntropy, PropertyObservable.TotalGibbs)
    regular_ideal = (PropertyObservable.IdealEnthalpy, PropertyObservable.IdealInternalEnergy,
                     PropertyObservable.IdealIsobaricHeatCapacity, PropertyObservable.IdealIsochoricHeatCapacity)
    for directions in ((salt,), (temperature, salt), (pressure, salt), (salt, salt)):
        rows = actions(0.0, *directions)
        # Two component families and one unordered pair family each have three rows.
        assert len(rows) == len(observables) + 6
        assert [r.pair for r in rows if r.observable == PropertyObservable.MaxwellStefanDiffusion] == [(0, 1), (0, 2), (1, 2)]
        for row in rows:
            expected = status.Available
            if row.observable in (PropertyObservable.Viscosity, PropertyObservable.ThermalConductivity,
                                  PropertyObservable.SelfDiffusion, PropertyObservable.MaxwellStefanDiffusion):
                assert row.value is None and row.action is None and row.status != status.Available
                continue
            if row.observable == PropertyObservable.IndependentIonConductivity:
                assert row.value == 0.0 and row.action is None and row.status == status.IonicInsertion
                continue
            if row.observable == PropertyObservable.Pressure:
                # Every direction tuple contains salt, so the pressure control contributes zero.
                assert row.value == 1e5 and row.action == 0.0
            elif row.component in (1, 2) or (directions == (salt, salt) and row.observable not in regular_ideal):
                expected = status.IonicInsertion
            elif row.observable == PropertyObservable.SpeedOfSound:
                # The water center has a mass, but the inserted ions have none.
                expected = status.MissingMolarMass
            elif (directions == (salt,) and row.observable in entropy) or (
                directions == (temperature, salt) and row.observable == PropertyObservable.TotalGibbs
            ):
                expected = status.SupportChange
            assert row.status == expected and np.isfinite(row.value), (directions, row.observable, row.component)
            assert (row.action is not None and np.isfinite(row.action)) == (expected == status.Available)

    index = observables.index(PropertyObservable.TotalEntropy)
    exact = actions(0.0, temperature, salt)[index].action
    center = actions(0.0, temperature)[index].action
    steps = (1e-4, 1e-5, 1e-6)
    differences = np.array([(actions(h, temperature)[index].action - center) / h for h in steps])
    errors = abs(differences - exact)
    evidence.observe("held-total-entropy-temperature-salt", exact=exact, steps=steps, differences=differences.tolist())
    assert np.all(errors[1:] < errors[:-1])
    assert errors[-1] < 0.6 * abs(differences[-1] - differences[-2])


def test_held_mixed_density_without_observables(evidence: Any) -> None:
    batch = held().pressure_actions(298.15, 1e5, x=[1.0, 0.0, 0.0], phase="liquid", observables=[],
                                    directions=[PressureActionDirection(1.0, 0.0, [0.0] * 3),
                                                PressureActionDirection(0.0, 0.0, [-2.0, 1.0, 1.0])])
    assert batch.density_status == _core.PropertyActionStatus.Available
    assert not batch.results and batch.density_mixed_action is not None
    same(evidence, "held-density-only-temperature-salt", batch.density_mixed_action, -88.99796775, atol=1e-8, rtol=0)


def test_multisalt_zero_weight_matches_finite_differences(evidence: Any) -> None:
    form = p3_forms()["polynomial"]
    ids = ("water", "sodium-cation", "potassium-cation", "magnesium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(parameters_json("held-2014-strategy2", 1), components=ids),
                    thermochemistry=record(*([form] * len(ids))))
    text = property_asl_record(model)
    q = np.array([298.15, 1e5, 1.0, 0.1, 0.0, 0.1, 0.3])
    central = model.state(q[0], P=q[1], x=q[2:] / q[2:].sum(), phase="liquid")
    assert central.log_fugacity_coefficient is not None
    values = [central.molar_density, central.total_enthalpy, *central.log_fugacity_coefficient]
    z = np.array([0, 0, 0, 1, 1, 2, -1])
    # These six directions span the physical chart. The charge-null identity
    # checks the remaining linear combination of each raw gradient and Hessian.
    directions = np.array([*np.eye(7)[:3], [0, 0, 0, 1, 0, 0, 1], [0, 0, 0, 0, 1, 0, 1], [0, 0, 0, 0, 0, 1, 2]])
    steps = (1e-3, 160.0, 1e-5, 1e-5, 2e-6, 1e-5)
    eps = np.finfo(float).eps
    for row, reference in enumerate(values):
        f0, _, _ = property_fgh(text, q, row, 0)
        f1, g1, _ = property_fgh(text, q, row, 1)
        f, g, H = property_fgh(text, q, row, 2)
        assert np.isfinite(f) and np.isfinite(g).all() and np.isfinite(H).all()
        assert reference is not None
        assert f0 == f1 == f and np.array_equal(g1, g)
        same(evidence, f"asl-zero-potassium-value-{row}", f, reference, atol=0.0, rtol=1e-10)
        assert abs(g @ z) <= 1e-10 * (abs(g) @ abs(z))
        assert np.all(abs(H @ z) <= 1e-10 * (abs(H) @ abs(z)))
        for d, h in zip(directions, steps, strict=True):
            fp, gp, _ = property_fgh(text, q + h * d, row, 1)
            if d[4]:  # KCl enters the absent potassium slot. Use a second-order one-sided difference.
                fm, gm, _ = property_fgh(text, q + 2.0 * h * d, row, 1)
                stencil = np.array([-3.0, 4.0, -1.0])
            else:
                fm, gm, _ = property_fgh(text, q - h * d, row, 1)
                stencil = np.array([0.0, 1.0, -1.0])
            operands = np.array([[f, *g], [fp, *gp], [fm, *gm]])
            difference = (stencil @ operands) / (2.0 * h)
            exact = np.array([g @ d, *(H @ d)])
            bound = np.array([1e-6, *([1e-5] * len(q))]) * abs(exact) + 10.0 * eps * (abs(stencil) @ abs(operands)) / (2.0 * h)
            evidence.observe(f"asl-zero-potassium-{row}-{d.tolist()}", exact=exact.tolist(),
                             difference=difference.tolist(), error_bound=bound.tolist())
            assert np.isfinite(difference).all() and np.all(abs(difference - exact) <= bound), (row, d, difference, exact, bound)


def test_nacl_single_ion_projector_consistency(evidence: Any) -> None:
    """Linear P = I - zz'/z'z aligns value, gradient, and Hessian across dilute, off-neutral, and pure-water faces."""
    form = p3_forms()["polynomial"]
    model = held(thermochemistry=record(form, form, form))
    text = property_asl_record(model)
    e_na = np.array([0.0, 0.0, 0.0, 1.0, 0.0])
    e_cl = np.array([0.0, 0.0, 0.0, 0.0, 1.0])

    # 1. Dilute electroneutral NaCl: both +h and -h one-sided slopes and Hessians agree with exact derivatives.
    q = np.array([298.15, 1e5, 1.0, 1e-8, 1e-8])
    f, g, H = property_fgh(text, q, 3, 2)  # Na+ ln phi
    for h in (4e-13, 2e-13):
        fp, gp, _ = property_fgh(text, q + h * e_na, 3, 1)
        fm, gm, _ = property_fgh(text, q - h * e_na, 3, 1)
        slope_plus, slope_minus = (fp - f) / h, (f - fm) / h
        hess_fd = (gp - gm) / (2.0 * h)
        evidence.observe(f"asl-dilute-nacl-na-h-{h}", exact=float(g[3]), plus=float(slope_plus), minus=float(slope_minus),
                         exact_hess_na=float(H[3, 3]), fd_hess_na=float(hess_fd[3]))
        assert abs(slope_plus - g[3]) <= 1e-4 * abs(g[3])
        assert abs(slope_minus - g[3]) <= 1e-4 * abs(g[3])
        assert abs(hess_fd[3] - H[3, 3]) <= 1e-6 * abs(H[3, 3])
        assert abs(hess_fd[4] - H[4, 3]) <= 1e-6 * abs(H[4, 3])

    # 2. Admitted off-neutral NaCl: mixed Hessian H[Na, Cl] matches FD of g[Na] with respect to Cl.
    q_off = np.array([298.15, 1e5, 1.0, 4e-13, 1e-13])
    _, _, H_off = property_fgh(text, q_off, 3, 2)
    h_off = 1e-16
    _, gp_off, _ = property_fgh(text, q_off + h_off * e_cl, 3, 1)
    _, gm_off, _ = property_fgh(text, q_off - h_off * e_cl, 3, 1)
    fd_mixed = (gp_off[3] - gm_off[3]) / (2.0 * h_off)
    evidence.observe("asl-off-neutral-nacl-mixed-hessian", exact=float(H_off[3, 4]), fd=float(fd_mixed))
    assert abs(fd_mixed - H_off[3, 4]) <= 1e-5 * abs(H_off[3, 4])

    # 3. Ion-free pure-water face: single-ion density step matches exact projected single-ion gradient.
    q_face = np.array([298.15, 1e5, 1.0, 0.0, 0.0])
    f_face, g_face, _ = property_fgh(text, q_face, 0, 1)
    for col, e_ion in ((3, e_na), (4, e_cl)):
        h_face = 5e-13
        fp_face, _, _ = property_fgh(text, q_face + h_face * e_ion, 0, 0)
        slope_face = (fp_face - f_face) / h_face
        evidence.observe(f"asl-face-density-single-ion-{col}", exact=float(g_face[col]), fd=float(slope_face))
        assert abs(slope_face - g_face[col]) <= 1e-2 * abs(g_face[col])


def test_non_electroneutral_weights_are_refused() -> None:
    """F3: every order and the endpoint audit refuse a charge-unbalanced composition; charged VLE is refused."""
    from epcsaft.idaes import check_state, property_configuration
    model, bad = charged("NaCl"), [0.96, 0.03, 0.01]
    message = "non-electroneutral composition: charge sum 0.0199"
    for fgh in (0, 1, 2):
        with pytest.raises(RuntimeError, match="epcsaft_property:invalid_input:" + message):
            property_fgh(property_asl_record(model), [298.15, 1.0e5, *bad], 2, fgh)
    m = aqueous_package(model)
    m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.temperature.fix(298.15)
    sb.pressure.fix(1.0e5)
    for j, v in zip(model.component_ids, bad, strict=True):
        sb.mole_frac_phase_comp["liquid", j].set_value(v)
    with pytest.raises(ParameterError, match=message):
        check_state(sb, "liquid")
    with pytest.raises(ValueError, match="a charged record admits only"):
        property_configuration(model, phases=("liquid", "vapor"), temperature_ref=298.15, pressure_ref=1.0e5, state_bounds={})


def test_charged_mixer_ipopt_round_trip(tmp_path: Path) -> None:
    """F4: an IDAES Mixer of two MgCl2 brines solves with no adapter refusal at any iterate, an exact outlet
    composition and closed energy balance. The ion fractions start above Ipopt's 0.01 bound push."""
    from idaes.core.solvers import get_solver  # type: ignore[import-untyped]
    from idaes.models.unit_models import Mixer, MomentumMixingType  # type: ignore[import-untyped]
    from epcsaft.idaes import asl_library, solve_with_diagnostics
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    os.environ["AMPLFUNC"] = "\n".join(filter(None, (os.environ.get("AMPLFUNC"), str(asl_library()))))
    model = charged("MgCl2")
    m = aqueous_package(model)
    m.fs.mix = Mixer(property_package=m.fs.props, inlet_list=["in1", "in2"], momentum_mixing_type=MomentumMixingType.equality)
    inlets = (((0.94, 0.02, 0.04), 298.15), ((0.955, 0.015, 0.03), 303.15))
    for port, (x, T) in zip((m.fs.mix.in1, m.fs.mix.in2), inlets, strict=True):
        port.flow_mol.fix(1.0)
        port.temperature.fix(T)
        port.pressure.fix(1.0e5)
        for j, v in zip(model.component_ids, x, strict=True):
            port.mole_frac_comp[0, j].fix(v)
    m.fs.mix.in2.pressure.unfix()  # pressure equality sets it; fixing both inlets over-specifies the mixer
    states = (m.fs.mix.in1_state[0], m.fs.mix.in2_state[0], m.fs.mix.mixed_state[0])
    for state, (x, _) in zip(states, (*inlets, inlets[0]), strict=True):
        for j, v in zip(model.component_ids, x, strict=True):
            state.mole_frac_comp[j].set_value(v)
            state.mole_frac_phase_comp["liquid", j].set_value(v)
    states[2].flow_mol.set_value(2.0)
    log = tmp_path / "ipopt.log"
    solve_with_diagnostics(solver, m, logfile=log, endpoints=((states[2], "liquid"),))
    assert "epcsaft_property failure" not in log.read_text()
    assert [value(states[2].mole_frac_comp[j]) for j in model.component_ids] == pytest.approx([0.9475, 0.0175, 0.035], abs=1e-10)
    flows = []
    for state in states:
        batch = model.pressure_actions(value(state.temperature), value(state.pressure), phase="liquid",
                                       x=[value(state.mole_frac_comp[j]) for j in model.component_ids],
                                       directions=[PressureActionDirection(0.0, 0.0, [0.0] * 3)], observables=[PropertyObservable.TotalEnthalpy])
        flows.append(value(state.flow_mol) * cast(float, batch.results[0].value))
    assert abs(flows[0] + flows[1] - flows[2]) <= 1e-8 * sum(map(abs, flows))


THETA_STAR, STATES = (0.01, 151.03), {"liquid": (180.0, 3.0e6), "vapor": (250.0, 1.0e6)}
OBSERVABLES = [PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient]


def active(parameters: Parameters) -> list[ActiveParameter]:
    return [regression.active_parameter(parameters, "k_ij", ("methane", "ethane")),
            regression.active_parameter(parameters, "dispersion_energy_over_k", "methane")]


def methane_ethane(theta: tuple[float, float] | None = None) -> Mixture:
    """Gross-Sadowski 2001 methane/ethane with k_ij and methane eps/k active and cp 30 J/(mol K) on [150, 350] K;
    theta edits the packet JSON (k_ij -, eps/k K)."""
    mapping = json.loads(parameters_json("gross-2001-methane-ethane", 3).read_text())
    if theta is not None:
        mapping["pairs"][0]["coefficients"][0]["value"]["magnitude"] = theta[0]
        methane = next(c for c in mapping["components"] if c["component_id"] == "methane")
        next(k for k in methane["coefficients"] if k["identity"].endswith("dispersion_energy_over_k"))["value"]["magnitude"] = theta[1]
    parameters = Parameters.from_mapping(mapping, components=("methane", "ethane"))
    form = IdealPolynomial([30.0, 0.0], 300.0, 1000.0, 50.0)
    return Mixture(parameters, thermochemistry=record(form, form, lower=150.0, upper=350.0), active_parameters=active(parameters))


def test_check_state_uses_current_active_parameters() -> None:
    from idaes.core import FlowsheetBlock
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock

    from epcsaft.idaes import check_state, property_configuration

    model, shifted = methane_ethane(), methane_ethane(THETA_STAR)
    T, P = STATES["liquid"]
    x = [0.3, 0.7]
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(
        model, phases=("liquid",), temperature_ref=T, pressure_ref=P,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (150, T, 350), "pressure": (5e4, P, 1e7)},
    ))
    m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.temperature.set_value(T)
    sb.pressure.set_value(P)
    for j, fraction in zip(model.component_ids, x, strict=True):
        sb.mole_frac_phase_comp["liquid", j].set_value(fraction)
    for var, fitted in zip(m.fs.props.epcsaft_active_parameter.values(), THETA_STAR, strict=True):
        var.set_value(fitted)

    expected = shifted.pressure_actions(T, P, x=x, phase="liquid", observables=[], directions=[])
    actual = check_state(sb, "liquid")
    assert expected.molar_density is not None
    assert actual.molar_density == expected.molar_density
    assert actual.diagnostics.returned_branch == expected.diagnostics.returned_branch


@pytest.mark.parametrize(
    "phase,T,P,branch,warning,error",
    [
        ("liquid", 180.0, 3e6, DensityBranch.Liquid, None, None),
        ("liquid", 300.0, 1e5, DensityBranch.Unspecified,
         "Requested liquid; returned branch Unspecified; stable_root_count=1; "
         "phase identity is not established by the finite search", None),
        ("vapor", 180.0, 3e6, None, None, "branch_mismatch: requested vapor, returned DensityBranch.Liquid"),
        # This pressure empties the native search domain, exercising its failure message transport.
        ("liquid", 300.0, 1e25, None, None, "density domain is empty"),
    ],
    ids=["classified", "unclassified", "wrong-side", "no-density"],
)
def test_check_endpoint_matches_state(
    phase: str, T: float, P: float, branch: DensityBranch | None, warning: str | None, error: str | None,
) -> None:
    from idaes.core import FlowsheetBlock
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock

    from epcsaft.idaes import check_endpoint, check_state, property_configuration

    model, x = methane_ethane(), [0.3, 0.7]
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(
        model, phases=(phase,), temperature_ref=T, pressure_ref=P,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (150, T, 350), "pressure": (5e4, P, max(1e7, P))},
    ))
    m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.temperature.set_value(T)
    sb.pressure.set_value(P)
    for j, fraction in zip(model.component_ids, x, strict=True):
        sb.mole_frac_phase_comp[phase, j].set_value(fraction)
    for var, fitted in zip(m.fs.props.epcsaft_active_parameter.values(), THETA_STAR, strict=True):
        var.set_value(fitted)

    densities = []
    audits: tuple[Callable[[], Any], ...] = (
        lambda: check_endpoint(model, phase, T, P, x, THETA_STAR),
        lambda: check_state(sb, phase),
    )
    for audit in audits:
        with warnings.catch_warnings(record=True) as reported:
            warnings.simplefilter("always")
            if error is None:
                batch = audit()
                assert batch.molar_density is not None and np.isfinite(batch.molar_density)
                assert batch.diagnostics.returned_branch == branch
                densities.append(batch.molar_density.hex())
            else:
                with pytest.raises(RuntimeError) as refused:
                    audit()
                assert str(refused.value) == error
        assert [(item.category, str(item.message)) for item in reported] == (
            [] if warning is None else [(RuntimeWarning, warning)]
        )
        assert all(item.filename == __file__ and item.lineno == audit.__code__.co_firstlineno for item in reported)
    if error is None:
        assert densities[0] == densities[1]


def native_columns(model: Mixture, phase: str) -> tuple[list[float], list[list[float]], dict[tuple[int, int], list[float]]]:
    """Rows at x_methane 0.3: values, raw actions along (T, P, k_ij, eps/k) and their second actions, i <= j. As in
    the callback, the first call's exhaustive root search anchors every later direction."""
    zero, (T, P) = [0.0, 0.0], STATES[phase]
    directions = [PressureActionDirection(1.0, 0.0, zero), PressureActionDirection(0.0, 1.0, zero)]
    directions += [PressureActionDirection(0.0, 0.0, zero, [ParameterActionDirection(a.family, list(a.indices), 1.0)])
                   for a in active(model.parameters)]
    def batch(*k: int, anchor: Any = None) -> Any:
        return model.pressure_actions(T, P, x=[0.3, 0.7], phase=phase, observables=OBSERVABLES,
                                      directions=[directions[i] for i in k], anchor=anchor)
    first = [batch(0)]
    anchor = model.state(T, rho=first[0].molar_density, x=[0.3, 0.7])
    first += [batch(k, anchor=anchor) for k in range(1, 4)]
    second = {(i, j): batch(i, j, anchor=anchor) for j in range(4) for i in range(j + 1)}
    values = [first[0].molar_density, *(r.value for r in first[0].results)]
    gradient = [[b.density_action[0] for b in first], *([b.results[r].action for b in first] for r in range(3))]
    return values, gradient, {k: [b.density_mixed_action, *(r.action for r in b.results)] for k, b in second.items()}


@pytest.mark.parametrize("phase", STATES)
def test_parameter_columns_equal_engine(phase: str) -> None:
    """F1: at the packet values every row and its (T, P, theta) gradient and Hessian equal the direct Engine bitwise;
    at theta* = (0.01, 151.03 K) they match a model built from the edited packet to 1e-12 relative."""
    model, columns = methane_ethane(), (0, 1, 4, 5)  # q = (T, P, w_methane, w_ethane, k_ij, eps/k)
    text, theta0 = property_asl_record(model), model.active_parameter_values
    assert theta0 == [0.0, 150.03]
    for theta, direct in ((theta0, model), (list(THETA_STAR), methane_ethane(THETA_STAR))):
        values, gradient, hessian = native_columns(direct, phase)
        for row in range(4):
            v, g, h = property_fgh(text, [*STATES[phase], 0.3, 0.7, *theta], row, 2, phase)
            got = [v, *(g[c] for c in columns), *(h[columns[i], columns[j]] for i, j in hessian)]
            want = [values[row], *gradient[row], *(entry[row] for entry in hessian.values())]
            if theta == theta0:
                assert [float(x).hex() for x in got] == [float(x).hex() for x in want], row
            else:
                assert got == pytest.approx(want, rel=1e-12, abs=0.0), row
    if phase == "liquid":
        assert property_fgh(text, [*STATES[phase], 0.3, 0.7, *theta0], 0, 0)[0] == pytest.approx(19347.938101423977, rel=1e-12)


@pytest.mark.parametrize("phase", STATES)
def test_parameter_columns_match_central_differences(phase: str) -> None:
    """F2, verification only: along k_ij (h 1e-5) and eps/k (h 1e-3 K), at h x {4, 1, 0.25}, the gradient (tau 1e-6) and
    every Hessian entry with a parameter (tau 1e-5) meet the charged-record criterion."""
    model = methane_ethane()
    text, eps = property_asl_record(model), float(np.finfo(float).eps)
    q = np.array([*STATES[phase], 0.3, 0.7, *model.active_parameter_values])
    exact = [property_fgh(text, q, row, 2, phase) for row in range(4)]
    for b, h0 in ((4, 1e-5), (5, 1e-3)):
        for h in (4 * h0, h0, 0.25 * h0):
            plus, minus = ([property_fgh(text, q + s * h * np.eye(6)[b], row, 1, phase) for row in range(4)] for s in (1, -1))
            for row, (_, gradient, hessian) in enumerate(exact):
                pairs = [(gradient[b], plus[row][0], minus[row][0], 1e-6)]
                pairs += [(hessian[a, b], plus[row][1][a], minus[row][1][a], 1e-5) for a in range(6)]
                for exact_value, fp, fm, tau in pairs:
                    assert abs((fp - fm) / (2 * h) - exact_value) <= tau * abs(exact_value) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (row, b, h)


def test_parameter_estimation_ipopt_round_trip(tmp_path: Path) -> None:
    """F3: two theta* liquid densities (180 K, 3 MPa; 160 K, 1 MPa; x_methane 0.3) recover theta* from the packet values
    through the IDAES adapter; the external AMPL Ipopt exits with code 0."""
    from idaes.core import FlowsheetBlock
    from idaes.core.solvers import get_solver
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock
    from epcsaft.idaes import asl_library, property_configuration, solve_with_diagnostics
    model, shifted = methane_ethane(), methane_ethane(THETA_STAR)
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    os.environ["AMPLFUNC"] = "\n".join(filter(None, (os.environ.get("AMPLFUNC"), str(asl_library()))))
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.props = GenericParameterBlock(**property_configuration(model, phases=("liquid",), temperature_ref=298.15, pressure_ref=1.0e5,
        state_bounds={"flow_mol": (0, 1, 10), "temperature": (150.0, 180.0, 350.0), "pressure": (5e4, 1e6, 1e7)}))
    m.fs.sb = m.fs.props.build_state_block([0, 1], defined_state=True)
    for i, (T, P) in enumerate(((180.0, 3.0e6), (160.0, 1.0e6))):
        sb = m.fs.sb[i]
        for var, v in ((sb.flow_mol, 1.0), (sb.temperature, T), (sb.pressure, P), (sb.mole_frac_comp["methane"], 0.3), (sb.mole_frac_comp["ethane"], 0.7)):
            var.fix(v)
        for j, v in (("methane", 0.3), ("ethane", 0.7)):
            sb.mole_frac_phase_comp["liquid", j].set_value(v)
        target = shifted.pressure_actions(T, P, x=[0.3, 0.7], phase="liquid", observables=[],
                                          directions=[PressureActionDirection(0.0, 0.0, [0.0, 0.0])]).molar_density
        sb.add_component("density_target", Constraint(expr=sb.dens_mol_phase["liquid"] == target))
    m.fs.props.epcsaft_active_parameter.unfix()
    log = tmp_path / "ipopt.log"
    result = solve_with_diagnostics(solver, m, logfile=log)
    assert "epcsaft_property failure" not in log.read_text()
    assert result.solver.error_rc == 0
    for got, want in zip(m.fs.props.epcsaft_active_parameter.values(), THETA_STAR, strict=True):
        assert abs(value(got) - want) <= 1e-6 * max(abs(want), 1.0)


# Halite, Held 2014 strategy 2 with the Clarke and Glew 1985 law (tests/equilibrium/test_pure_solid.py declarations).
HALITE_STATES = {(298.15, 101325.0): 2.9798907485513784, (308.15, 5.0e6): -4.222988528574211, (288.15, 2.0e5): 1.0162202782260785}


def halite() -> tuple[Mixture, str, Any, Any]:
    model = held(active=tuple(item for _, item, _ in HALITE_PARAMETERS))
    declared = halite_in_water(10.0)
    solid, reference = declared.solids[0], declared.neutral_reference
    assert reference is not None
    return model, property_asl_record(model, solids=[solid._native(model)], neutral_reference=reference._native(model)), solid, reference


def test_property_solvent_preserves_solid_and_active_columns() -> None:
    model, legacy, solid, reference = halite()
    package = aqueous_package(model, solids=(solid,), neutral_reference=reference, solvent="water")
    options = package.fs.props.get_phase("liquid").config.equation_of_state_options
    text, rows = options["record"], options["rows"]
    assert text == legacy.replace("6:solids,", "7:solvent,5:water,6:solids,")
    assert rows == {
        "density": 0, "molar_enthalpy": 1, "first_ln_fugacity_coefficient": 2, "first_solid": 5,
        "osmotic_pressure": 6, "osmotic_pressure_constant_volume": 7, "ln_solvent_activity": 8,
        "compressibility_factor": 9, "speed_of_sound": 10, "isothermal_compressibility": 11,
        "isobaric_expansivity": 12, "joule_thomson_coefficient": 13, "bulk_relative_permittivity": 14,
    }
    q = [298.15, 101325.0, 0.9, 0.05, 0.05, *model.active_parameter_values]
    for row in (rows["first_ln_fugacity_coefficient"], rows["first_solid"]):
        for got, expected in zip(property_fgh(text, q, row, 2), property_fgh(legacy, q, row, 2), strict=True):
            np.testing.assert_array_equal(got, expected)


def test_property_solvent_in_both_phase_records() -> None:
    from epcsaft.idaes import property_configuration

    model = methane_ethane()

    def configured(solvent: str | None) -> Any:
        config = property_configuration(model, phases=("liquid", "vapor"), temperature_ref=200., pressure_ref=1e5,
                                        state_bounds={}, solvent=solvent)
        return config["phases"]["liquid"]["equation_of_state_options"]

    options, original = configured("ethane"), configured(None)
    assert options["rows"] == original["rows"]
    assert options["rows"]["osmotic_pressure"] == 4
    q = [*STATES["liquid"], 0.31, 0.69, *model.active_parameter_values]
    for key in ("record", "equilibrium_record"):
        text, legacy = options[key], original[key]
        assert legacy == property_asl_record(model, key == "equilibrium_record")
        assert text == legacy.replace("6:solids,", "7:solvent,6:ethane,6:solids,")
        assert property_fgh(text, q, 0, 0)[0] == property_fgh(legacy, q, 0, 0)[0]
    with pytest.raises(ValueError, match="liquid phase"):
        property_configuration(model, phases=("vapor",), temperature_ref=200., pressure_ref=1e5, state_bounds={}, solvent="ethane")


def test_property_solvent_writer_and_reader_refuse_invalid_declarations() -> None:
    model = charged("NaCl")
    text = property_asl_record(model, solvent="water")
    q = [298.15, 1e5, *CHARGED["NaCl"][2]]
    for solvent, cause in (("", "component ID"), ("H2O", "component ID"), ("sodium-cation", "neutral")):
        with pytest.raises(ValueError, match=cause):
            property_asl_record(model, solvent=solvent)
        tampered = text.replace("7:solvent,5:water,", f"7:solvent,{len(solvent)}:{solvent},")
        with pytest.raises(RuntimeError, match="invalid_input:ASL solvent.*" + cause):
            property_fgh(tampered, q, 0, 0)
    with pytest.raises(RuntimeError, match="invalid_input:malformed netstring"):
        property_fgh(text.replace("7:solvent,5:water,", "7:solvent,4:water,"), q, 0, 0)


def test_halite_solid_row_values() -> None:
    """F1: the solid row l_s at three (T, P) and the saturation residual sum nu (ln x + ln phi) - l_s at each native
    saturated liquid (10 mol/kg feed)."""
    model, text, _, _ = halite()
    theta = model.active_parameter_values
    for (T, P), target in HALITE_STATES.items():
        result = solve_equilibrium(model, halite_in_water(10.0, temperature=T, pressure=P))
        assert result.success, result.message
        x = result.mole_fractions[:3]
        q = [T, P, *x, *theta]
        row = property_fgh(text, q, 5, 0)[0]
        assert row == pytest.approx(target, rel=1e-12, abs=0.0)
        residual = np.log(x[1]) + np.log(x[2]) + property_fgh(text, q, 3, 0)[0] + property_fgh(text, q, 4, 0)[0] - row
        assert abs(residual) <= 1e-12, (T, P, residual)


@pytest.mark.parametrize("temperature", [287.0, 310.0])
def test_halite_solid_row_outside_interval(temperature: float) -> None:
    model, text, _, _ = halite()
    q = [temperature, 101325.0, 0.9, 0.05, 0.05, *model.active_parameter_values]
    with pytest.raises(RuntimeError, match=r"epcsaft_property:OutsideInterval:5: solid halite:"):
        property_fgh(text, q, 5, 0)


def test_halite_solid_row_uses_system_pressure_for_bound() -> None:
    model, unbounded, solid, reference = halite()
    solid.pressure_min_pa = 200000.0
    bounded = property_asl_record(model, solids=[solid._native(model)], neutral_reference=reference._native(model))
    tail = [0.9, 0.05, 0.05, *model.active_parameter_values]
    with pytest.raises(RuntimeError, match=r"OutsideInterval:5: solid halite: .*pressure outside reaction correlation"):
        property_fgh(bounded, [298.15, 101325.0, *tail], 5, 0)
    q = [298.15, 200000.0, *tail]
    assert property_fgh(bounded, q, 5, 0)[0] == property_fgh(unbounded, q, 5, 0)[0]


def test_halite_record_with_thermochemistry() -> None:
    model, without, solid, reference = halite()
    form = IdealPolynomial([30.0, 0.0], 300.0, 1000.0, 50.0)
    thermal = Mixture(held_parameters(), thermochemistry=record(form, form, form),
                      active_parameters=[item for _, item, _ in HALITE_PARAMETERS])
    text = property_asl_record(thermal, solids=[solid._native(thermal)], neutral_reference=reference._native(thermal))
    start, end = text.index("1:1,17:standard_pressure,"), text.index("6:solids,")
    assert text[:start] + "1:0," + text[end:] == without
    for temperature, pressure in HALITE_STATES:
        q = [temperature, pressure, 0.9, 0.05, 0.05, *model.active_parameter_values]
        assert property_fgh(text, q, 5, 0)[0] == property_fgh(without, q, 5, 0)[0]


def test_halite_solid_row_derivatives() -> None:
    """F2, verification only: the exact (T, P, theta) gradient and Hessian of l_s at 298.15 K / 101325 Pa against central
    differences at h x {4, 1, 0.25} (T 1e-3 K, P 10 Pa, theta 1e-5 max(1, |theta|)), charged-record criterion; weight
    columns are exactly zero."""
    model, text, _, _ = halite()
    q = np.array([298.15, 101325.0, 0.9, 0.05, 0.05, *model.active_parameter_values])
    _, gradient, hessian = property_fgh(text, q, 5, 2)
    # L' + C_T + 2/T from the Clarke and Glew law and the reference owner's C_T = 4.535300259138e-02 /K.
    assert gradient[0] == pytest.approx(0.057281431319578, rel=1e-12, abs=0.0)
    assert gradient[1] == pytest.approx(-1.9727533317e-05, rel=1e-9, abs=0.0)
    assert gradient[5:] == pytest.approx([-0.026460606675, -6.717131305308, 10.122788806475], rel=1e-10, abs=0.0)
    assert not gradient[2:5].any() and not hessian[2:5].any()
    eps, columns = float(np.finfo(float).eps), (0, 1, 5, 6, 7)
    for b in columns:
        h0 = 1e-3 if b == 0 else 10.0 if b == 1 else 1e-5 * max(1.0, abs(q[b]))
        for h in (4 * h0, h0, 0.25 * h0):
            plus, minus = property_fgh(text, q + h * np.eye(8)[b], 5, 1), property_fgh(text, q - h * np.eye(8)[b], 5, 1)
            pairs = [(gradient[b], plus[0], minus[0], 1e-6)]
            pairs += [(hessian[a, b], plus[1][a], minus[1][a], 1e-5) for a in columns]
            for exact, fp, fm, tau in pairs:
                assert abs((fp - fm) / (2 * h) - exact) <= tau * abs(exact) + 10 * eps * (abs(fp) + abs(fm)) / (2 * h), (b, h)


def test_halite_saturation_ipopt(tmp_path: Path) -> None:
    """F3: an IDAES aqueous state at 298.15 K / 101325 Pa, 1 mol of solution with Na+ = Cl-, molality started at 5 mol/kg,
    solves solid_saturation == 0 to the native saturated molality (intensive, so the basis is free). T, P and theta are fixed: this qualifies the row
    value and its wiring; F2 owns the columns."""
    from idaes.core.solvers import get_solver
    from idaes.core.util.model_statistics import degrees_of_freedom  # type: ignore[import-untyped]
    from epcsaft.idaes import asl_library, solid_saturation, solve_with_diagnostics
    solver = get_solver()
    if not solver.available(exception_flag=False):
        pytest.skip("IDAES Ipopt executable unavailable")
    solver.options["tol"] = 1e-12
    os.environ["AMPLFUNC"] = "\n".join(filter(None, (os.environ.get("AMPLFUNC"), str(asl_library()))))
    model, _, solid, reference = halite()
    m = aqueous_package(model, solids=(solid,), neutral_reference=reference)
    m.fs.sb = m.fs.props.build_state_block([0], defined_state=True)
    sb = m.fs.sb[0]
    sb.temperature.fix(298.15)
    sb.pressure.fix(101325.0)
    start = 5.0 * WATER_MOLAR_MASS  # mol Na+ per mol water
    for j, v in zip(model.component_ids, (1.0, start, start), strict=True):
        sb.mole_frac_comp[j].set_value(v / (1.0 + 2.0 * start))
        sb.mole_frac_phase_comp["liquid", j].set_value(v / (1.0 + 2.0 * start))
    sb.flow_mol.fix(1.0)
    sb.neutral = Constraint(expr=sb.mole_frac_comp["sodium-cation"] == sb.mole_frac_comp["chloride-anion"])
    sb.closure = Constraint(expr=sum(sb.mole_frac_comp.values()) == 1.0)
    sb.saturation = Constraint(expr=solid_saturation(sb, "liquid", 0) == 0.0)
    assert degrees_of_freedom(m) == 0
    log = tmp_path / "ipopt.log"
    result = solve_with_diagnostics(solver, m, logfile=log)
    assert "epcsaft_property failure" not in log.read_text()
    assert result.solver.error_rc == 0
    molality = value(sb.mole_frac_comp["sodium-cation"]) / (value(sb.mole_frac_comp["water"]) * WATER_MOLAR_MASS)
    assert molality == pytest.approx(6.29890460910619, rel=1e-10, abs=0.0)


def test_scalar_k_solid_refused() -> None:
    """F4: every solid row carries a T column, so a scalar-K solid is refused when the record is built."""
    model, _, solid, reference = halite()
    native = solid._native(model)
    native.correlation, native.equilibrium_constant = None, 2.0
    with pytest.raises(ValueError, match=r"ASL solid rows require a ln K\(T\) law"):
        property_asl_record(model, solids=[native], neutral_reference=reference._native(model))


def test_constant_arguments_keep_the_other_columns() -> None:
    """A1: at a new q, a call with arguments marked constant (dig) writes none of their entries, and its value and other
    entries equal those of the unmarked call that follows bitwise; that call's constant-argument columns are nonzero."""
    from epcsaft.idaes import PropertyExternalFunction, asl_library
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    gas, solid = property_asl_record(methane_ethane()), halite()
    theta = solid[0].active_parameter_values
    cases = [(gas, [*STATES["liquid"], 0.31, 0.69, 0.0, 150.03], range(4), (0, 1)),
             (gas, [*STATES["liquid"], 0.32, 0.68, 0.0, 150.03], range(4), (4, 5)),
             (solid[1], [298.15, 1.5e5, 0.9, 0.05, 0.05, *theta], [5], (0,))]
    for text, q, rows, constant in cases:
        n, fixed = len(q), [i in constant for i in range(len(q))]
        pairs = [(i, j) for j in range(n) for i in range(j + 1)]
        dead = [*(fixed[i] for i in range(n)), *(fixed[i] or fixed[j] for i, j in pairs)]
        for row in rows:
            masked, full = (callback._evaluate([*q, text, str(row), "0"], [*f, False, False, False], 2) for f in (fixed, [False] * n))
            got, want = ([v, *g[:n], *h[:len(pairs)]] for v, g, h in (masked, full))
            assert [x for x, d in zip(got[1:], dead, strict=True) if d] == [0.0] * sum(dead), (q, row)
            assert [x.hex() for x, d in zip(got, [False, *dead], strict=True) if not d] == [
                x.hex() for x, d in zip(want, [False, *dead], strict=True) if not d], (q, row)
            assert all(full[1][i] != 0.0 for i in constant), (q, row)


@pytest.mark.parametrize("constant_first", [True, False])
def test_constant_temperature_at_thermochemistry_endpoint(constant_first: bool) -> None:
    """At 350 K the T action is refused, and the value and the other gradient entries remain available."""
    from epcsaft.idaes import PropertyExternalFunction
    callback = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    args = [350.0, 1.0e6, 0.3, 0.7, 0.0, 150.03, property_asl_record(methane_ethane()), "1", "1"]
    if not constant_first:
        args[2:4] = [0.4, 0.6]  # a fresh state for the reverse request order
    value_before, _, _ = callback._evaluate(args, [False] * 9, 0)
    for constant in (constant_first, not constant_first):
        if constant:
            v, g, _ = callback._evaluate(args, [True, *[False] * 8], 1)
            assert v.hex() == value_before.hex() and g[0] == 0.0 and all(np.isfinite(g[1:6])) and g[1] != 0.0
        else:
            with pytest.raises(RuntimeError, match=r"thermochemistry interval at T=350 K"):
                callback._evaluate(args, [False] * 9, 1)
    assert callback._evaluate(args, [False] * 9, 0)[0].hex() == value_before.hex()


def test_pressure_property_first_order() -> None:
    """Order promotion preserves the gradient and a first-order request leaves each live pair NaN."""
    from epcsaft.idaes import PropertyExternalFunction
    library = str(asl_library())
    exact = PropertyExternalFunction(library=library, function="epcsaft_pressure_property")
    first = PropertyExternalFunction(library=library, function="epcsaft_pressure_property_first_order")
    text = property_asl_record(methane_ethane())
    args = [250.0, 1.0e6, 0.72, 1.28, 0.0, 150.03, text, "2", "1"]
    fixed = [True, True, *[False] * 7]
    n = 6
    before = first._evaluate(args, fixed, 2)
    value, gradient, hessian = exact._evaluate(args, fixed, 2)
    assert np.isfinite(hessian[8]) and hessian[8] != 0.0  # packed mixed amount entry (2, 3)
    after = first._evaluate(args, fixed, 2)
    for v, g, h in (before, after):
        assert [x.hex() for x in [v, *g[2:n]]] == [x.hex() for x in [value, *gradient[2:n]]]
        assert all(np.isnan(h[j * (j + 1) // 2 + i]) for j in range(2, n) for i in range(2, j + 1))


def test_pressure_property_derivatives_with_greybox() -> None:
    from numpy.typing import NDArray
    from pyomo.contrib.pynumero.asl import AmplInterface  # type: ignore[import-untyped]
    from pyomo.contrib.pynumero.interfaces.external_grey_box import ExternalGreyBoxBlock, ExternalGreyBoxModel  # type: ignore[import-untyped]
    from pyomo.contrib.pynumero.interfaces.pyomo_grey_box_nlp import PyomoNLPWithGreyBoxBlocks  # type: ignore[import-untyped]
    from pyomo.contrib.pynumero.interfaces.pyomo_nlp import PyomoNLP  # type: ignore[import-untyped]
    from pyomo.environ import Objective, Var
    from scipy.sparse import coo_matrix  # type: ignore[import-untyped]

    from epcsaft.idaes import PropertyExternalFunction

    if not AmplInterface.available():
        pytest.skip("PyNumero ASL library unavailable; run `idaes get-extensions`")

    class Quadratic(ExternalGreyBoxModel):  # type: ignore[misc]
        def input_names(self) -> list[str]:
            return ["temperature"]

        def equality_constraint_names(self) -> list[str]:
            return ["quadratic"]

        def set_input_values(self, values: NDArray[np.float64]) -> None:
            self.temperature = float(values[0])

        def evaluate_equality_constraints(self) -> NDArray[np.float64]:
            return np.array([self.temperature**2 - 250.0**2])

        def evaluate_jacobian_equality_constraints(self) -> Any:
            return coo_matrix(([2.0 * self.temperature], ([0], [0])), shape=(1, 1))

        def set_equality_constraint_multipliers(self, multipliers: NDArray[np.float64]) -> None:
            self.multiplier = float(multipliers[0])

        def evaluate_hessian_equality_constraints(self) -> Any:
            return coo_matrix(([2.0 * self.multiplier], ([0], [0])), shape=(1, 1))

    model = ConcreteModel()
    model.temperature = Var(initialize=250.0)
    model.weight = Var(initialize=0.72)
    model.property = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property")
    model.fugacity = Constraint(expr=model.property(
        model.temperature, 1.0e6, model.weight, 1.28, 0.0, 150.03, property_asl_record(methane_ethane()), "2", "1"
    ) == 0.0)
    model.cost = Objective(expr=0.0)
    stock = PyomoNLP(model)
    stock.set_duals(np.array([2.0]))

    model.grey = ExternalGreyBoxBlock()
    model.grey.set_external_model(Quadratic(), inputs=[model.temperature])
    mixed = PyomoNLPWithGreyBoxBlocks(model)
    mixed.set_duals(np.array([2.0, 0.0]))  # isolate the ASL row's Hessian contribution
    columns = [mixed.primals_names().index(name) for name in stock.primals_names()]
    row = mixed.constraint_names().index("fugacity")
    mixed_jacobian = mixed.evaluate_jacobian().toarray()
    assert mixed.n_constraints() == 2
    assert mixed_jacobian[1, mixed.primals_names().index("temperature")] == 500.0
    jacobian, hessian = stock.evaluate_jacobian().toarray(), stock.evaluate_hessian_lag().toarray()
    assert np.isfinite(jacobian).all() and np.count_nonzero(jacobian) == 2
    assert np.isfinite(hessian).all() and np.count_nonzero(hessian) == 4
    np.testing.assert_array_equal(mixed_jacobian[[row]][:, columns], jacobian)
    np.testing.assert_array_equal(mixed.evaluate_hessian_lag().toarray()[np.ix_(columns, columns)], hessian)


OSMOTIC_ROWS = ("osmotic_pressure", "osmotic_pressure_constant_volume", "ln_solvent_activity")
RESPONSE_ROWS = {
    "compressibility_factor": (PropertyObservable.CompressibilityFactor, 1.0),
    "speed_of_sound": (PropertyObservable.SpeedOfSound, 1.0),  # m/s
    "isothermal_compressibility": (PropertyObservable.IsothermalCompressibility, 1e-9),  # 1/GPa
    "isobaric_expansivity": (PropertyObservable.IsobaricExpansivity, 1e-3),  # 1/kK
    "joule_thomson_coefficient": (PropertyObservable.JouleThomsonCoefficient, 1e-6),  # K/MPa
}
MECHANICAL_ROWS = ("compressibility_factor", "isothermal_compressibility", "isobaric_expansivity")


def slice8_options(model: Mixture, phases: tuple[str, ...] = ("liquid",), **declared: Any) -> Any:
    config = property_configuration(model, phases=phases, temperature_ref=298.15, pressure_ref=1e5,
                                    state_bounds={}, **declared)
    return config["phases"][phases[0]]["equation_of_state_options"]


def liquid_pressure_error(state: State) -> float:
    closure = state.density_pressure_closure
    assert closure and closure.requested_tolerance_met
    assert state.returned_density_branch == DensityBranch.Liquid
    assert state.pressure_density_derivative > 0
    return abs(closure.signed_residual_pa)


def osmotic_value_errors(model: Mixture, t: float, p: float, x: list[float], solvent: str) -> tuple[np.ndarray, np.ndarray]:
    s = model.component_ids.index(solvent)
    pure = [float(i == s) for i in range(len(x))]
    reference = model.reference(t, p, solvent_fractions=pure)
    result = reference.osmotic_pressure(x=x, solvent=solvent)
    assert result.status == OsmoticPressureStatus.Available, (t, p, x, result.cause)
    assert result.solution and result.pure_at_solution_pressure and result.candidate and result.value is not None
    assert 0 < result.value < p
    assert abs(result.candidate.residual_j_per_mol) <= result.chemical_tolerance_j_per_mol
    assert result.candidate.projected_error_pa <= result.candidate.pressure_tolerance_pa
    rt = R * t

    def fugacity(pressure: float, fractions: list[float], returned: State) -> tuple[State, float, float]:
        state = model.state(t, P=pressure, x=fractions, phase="liquid", derived_properties=True)
        dp = liquid_pressure_error(state) + liquid_pressure_error(returned)
        assert state.fugacity and state.partial_molar_volume and state.log_fugacity_coefficient
        f = state.fugacity[s]
        volume, ln_phi = state.partial_molar_volume[s], state.log_fugacity_coefficient[s]
        assert f is not None and f > 0. and volume is not None and ln_phi is not None
        # d ln(f_s)/dP = partial molar V_s/(RT) on each closed branch.
        return state, math.log(f), abs(volume) * dp / rt + 1e-12 * max(1., abs(ln_phi))

    _, ln_solution, e_solution = fugacity(p, x, result.solution)
    common, ln_common, e_common = fugacity(p, pure, result.pure_at_solution_pressure)
    shifted, ln_shifted, e_shifted = fugacity(p - result.value, pure, result.candidate.pure)
    e_pi = result.candidate.projected_error_pa + rt * shifted.molar_density * (e_solution + e_shifted)
    assert abs(ln_solution - ln_shifted) * rt * shifted.molar_density <= e_pi

    estimate = reference.osmotic_pressure_constant_volume(x=x, solvent=solvent)
    activity = reference.solvent_activity(x=x).solvent_activity
    assert estimate is not None and activity is not None and 0.0 < activity < 1.0
    ln_activity = math.log(activity)
    e_activity = e_solution + e_common
    assert abs(ln_activity - (ln_solution - ln_common)) <= e_activity
    e_cv = rt * (common.molar_density * e_activity + abs(ln_activity) * liquid_pressure_error(common)
                 / common.pressure_density_derivative)
    return np.array([result.value, estimate, ln_activity]), np.array([e_pi, e_cv, e_activity])


@cache
def slice8_response_sample(q: tuple[float, ...]) -> np.ndarray:
    t, p, w0, w1, kij, epsilon = q
    model = methane_ethane((kij, epsilon))
    x = [w0 / (w0 + w1), w1 / (w0 + w1)]
    state = model.state(t, P=p, x=x, phase="liquid", derived_properties=True)
    dp = liquid_pressure_error(state)
    actions = model.pressure_actions(t, p, x=x, phase="liquid", anchor=state,
                                     observables=[item[0] for item in RESPONSE_ROWS.values()],
                                     directions=[PressureActionDirection(0., 1., [0., 0.])])
    values, errors = [], []
    for (name, (_, scale)), response in zip(RESPONSE_ROWS.items(), actions.results, strict=True):
        v = getattr(state, name)
        assert v is not None and response.status == _core.PropertyActionStatus.Available and response.action is not None
        values.append(v)
        errors.append(abs(response.action) * dp + 1e-12 * max(scale, abs(v)))
    return np.array([values, errors])


@cache
def slice8_osmotic_sample(q: tuple[float, ...]) -> np.ndarray:
    t, p, *weights, epsilon = q
    # Shift the document's physical coefficient and rebuild a tape without active coordinates.
    # The compressed brine is a derivative witness using the EOS coefficients outside the fit's pressure range.
    source = charged("Born").parameters
    assert source._document is not None
    document = changed(_core.ParameterDocument(source._document), {"component/water/dispersion_energy_over_k": epsilon})
    model = Mixture(Parameters(_core.build_parameters(document), source.component_ids, source.site_ids))
    return np.array(osmotic_value_errors(model, t, p, [w / sum(weights) for w in weights], "water"))


def slice8_stencils(sample: Callable[[tuple[float, ...]], np.ndarray], q: np.ndarray, axes: dict[str, np.ndarray],
                    row: int, evidence: Any, name: str, patterns: list[tuple[str, ...]] | None = None,
                    ) -> list[tuple[tuple[str, ...], np.ndarray, float]]:
    steps = (1., 0.5, 0.25)

    def centered(at: np.ndarray, direction: np.ndarray, h: float,
                 read: Callable[[np.ndarray], np.ndarray]) -> np.ndarray:
        plus, minus = read(at + h * direction), read(at - h * direction)
        return np.array([plus[0] - minus[0], plus[1] + minus[1]]) / (2 * h)

    def read(at: np.ndarray) -> np.ndarray:
        return sample(tuple(at))[:, row]

    checks = []
    if patterns is None:
        patterns = [*((a,) for a in axes), ("T", "P"), ("T", "weight"), ("weight", "weight"),
                    ("weight", "epsilon"), ("P", "epsilon")]
    for directions in patterns:
        d = axes[directions[0]]
        if len(directions) == 1:
            ladder = np.array([centered(q, d, h, read) for h in steps])
        else:
            e = axes[directions[1]]
            ladder = np.array([centered(q, d, h, lambda at: centered(at, e, h, read)) for h in steps])
        (coarse, middle, fine), floors = ladder.T
        refinement = abs(fine - middle)
        # The fine O(h²) truncation is one third of the last change. As in the native osmotic
        # check, allow twice that estimate and propagate the operand error through both differences.
        allowance = 2 * refinement / 3 + floors[-1]
        evidence.observe(f"asl-slice8/{name}/native-stencil/{'/'.join(directions)}", steps=steps,
                         differences=ladder[:, 0].tolist(), floors=floors.tolist(), allowance=allowance)
        assert refinement <= abs(middle - coarse) + floors[-1] + floors[-2], (name, directions, ladder)
        assert 0 < allowance < abs(fine), (name, directions, ladder)
        checks.append((directions, ladder, allowance))
    return checks


@pytest.mark.parametrize("name", (*OSMOTIC_ROWS, *RESPONSE_ROWS))
def test_slice8_installed_actions(name: str, evidence: Any) -> None:
    """All eight selectors use exact installed actions in the raw weight and active parameter coordinates."""
    if name in OSMOTIC_ROWS:
        source = charged("Born").parameters
        model = Mixture(source, active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, (0,))])
        q = np.array([298.15, 5e7, 1.84, 0.08, 0.08, *model.active_parameter_values])
        weight_direction = np.array([0., 0., 0., 0.012, 0.012, 0.])
        sample, index = slice8_osmotic_sample, OSMOTIC_ROWS.index(name)
        options = slice8_options(model, solvent="water")
        scale = q[1] if index < 2 else 1.
    else:
        model = methane_ethane()
        q = np.array([200., 5e7, 0.30, 1.70, *model.active_parameter_values])
        weight_direction = np.array([0., 0., 0.025, 0., 0., 0.])
        sample, index = slice8_response_sample, tuple(RESPONSE_ROWS).index(name)
        options = slice8_options(model)
        _, scale = RESPONSE_ROWS[name]

    unit = np.eye(len(q))
    axes = {"T": 4 * unit[0], "P": 4e6 * unit[1], "weight": weight_direction, "epsilon": 4 * unit[-1]}
    expected, floor = sample(tuple(q))[:, index]
    evidence.observe(f"asl-slice8/{name}/native-value", coordinates=q.tolist(), value=float(expected), floor=float(floor))
    checks = slice8_stencils(sample, q, axes, index, evidence, name)
    row, text = options["rows"][name], options["record"]
    first = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property_first_order")
    args = [*q, text, str(row), "0"]
    fixed = [False] * len(args)
    initial = property_fgh(text, q, row, 0)[0]
    first_before = first._evaluate(args, fixed, 2)
    returned, gradient, hessian = property_fgh(text, q, row, 2)
    first_after = first._evaluate(args, fixed, 2)
    n = len(q)
    for v, g, h in (first_before, first_after):
        assert v == initial == returned
        np.testing.assert_array_equal(g[:n], gradient)
        assert np.isnan(h[:n * (n + 1) // 2]).all()
    assert np.isfinite(gradient).all() and np.isfinite(hessian).all()
    same(evidence, f"asl-slice8/{name}/value", returned, expected, atol=floor + 1e-12 * scale, rtol=1e-10)

    if name in OSMOTIC_ROWS:
        # A neutral salt increment cannot detect spurious motion along the charge vector.
        z = np.array([0., 0., 0., 1., -1., 0.])
        assert abs(gradient @ z) <= 1e-10 * (abs(gradient) @ abs(z))
        assert np.all(abs(hessian @ z) <= 1e-10 * (abs(hessian) @ abs(z)))

    # Reuse the serialized record but change its live parameter, then return to the original point.
    shifted = q + axes["epsilon"]
    shifted_value, shifted_floor = sample(tuple(shifted))[:, index]
    same(evidence, f"asl-slice8/{name}/shifted-epsilon", property_fgh(text, shifted, row, 0)[0],
         shifted_value, atol=shifted_floor + 1e-12 * scale, rtol=1e-10)
    assert property_fgh(text, q, row, 0)[0] == initial

    for directions, ladder, allowance in checks:
        a = axes[directions[0]]
        exact = float(gradient @ a) if len(directions) == 1 else float(a @ hessian @ axes[directions[1]])
        same(evidence, f"asl-slice8/{name}/{'/'.join(directions)}", exact, ladder[-1, 0], atol=allowance, rtol=0.)


@pytest.mark.parametrize("pure", [False, True], ids=["finite-mixture", "pure-solvent"])
def test_slice8_documented_ethane_solvent(pure: bool, evidence: Any) -> None:
    model = methane_ethane()
    t, p = 200., 5e7
    x = [0., 1.] if pure else [0.15, 0.85]
    options = slice8_options(model, solvent="ethane")
    q = [t, p, *(2 * fraction for fraction in x), *model.active_parameter_values]
    if pure:
        reference = model.reference(t, p, solvent_fractions=x)
        result = reference.osmotic_pressure(x=x, solvent="ethane")
        assert result.status == OsmoticPressureStatus.Available
        assert result.value == result.osmotic_pressure_constant_volume == 0.
        assert result.candidate
        liquid_pressure_error(result.candidate.pure)
        expected, floors = np.zeros((2, len(OSMOTIC_ROWS)))
    else:
        expected, floors = osmotic_value_errors(model, t, p, x, "ethane")
    for name, native, floor in zip(OSMOTIC_ROWS, expected, floors, strict=True):
        actual = property_fgh(options["record"], q, options["rows"][name], 0)[0]
        if pure:
            assert actual == 0., name
        else:
            same(evidence, f"asl-slice8/ethane/{name}", actual, native, atol=floor, rtol=1e-10)


@pytest.mark.parametrize("name", OSMOTIC_ROWS)
def test_slice8_osmotic_requires_liquid_solvent(name: str) -> None:
    model = methane_ethane()
    vapor = [*STATES["vapor"], 0.6, 1.4, *model.active_parameter_values]
    phases = ("liquid", "vapor")
    with_solvent = slice8_options(model, phases, solvent="ethane")
    no_solvent = slice8_options(model, phases)
    with pytest.raises(RuntimeError, match=r"(?i)liquid"):
        property_fgh(with_solvent["equilibrium_record"], vapor, with_solvent["rows"][name], 0, phase="vapor")
    liquid = [200., 5e7, 0.3, 1.7, *model.active_parameter_values]
    with pytest.raises(RuntimeError, match=r"(?i)solvent"):
        property_fgh(no_solvent["equilibrium_record"], liquid, no_solvent["rows"][name], 0)


def test_slice8_mechanical_rows_without_calorics(evidence: Any) -> None:
    model = Mixture(methane_ethane().parameters)
    options = slice8_options(model, ("vapor",))
    text, rows = options["record"], options["rows"]
    t, p = STATES["vapor"]
    x = [0.3, 0.7]
    q = [t, p, *x]
    state = model.state(t, P=p, x=x, phase="vapor", derived_properties=True)
    assert state.returned_density_branch == DensityBranch.Vapor
    assert state.speed_of_sound is None and state.joule_thomson_coefficient is None
    for name in ("speed_of_sound", "joule_thomson_coefficient"):
        with pytest.raises(RuntimeError, match=r"(?i)missing_?thermochemistry"):
            property_fgh(text, q, rows[name], 0, phase="vapor")
    for name in MECHANICAL_ROWS:
        v, g, h = property_fgh(text, q, rows[name], 2, phase="vapor")
        assert np.isfinite(g).all() and np.isfinite(h).all()
        same(evidence, f"asl-slice8/no-calorics/{name}", v, getattr(state, name),
             atol=1e-12 * RESPONSE_ROWS[name][1], rtol=1e-10)


def test_slice8_one_bar_refusal_retains_common_pressure_rows(evidence: Any) -> None:
    model = charged("Born")
    options = slice8_options(model, solvent="water")
    text, rows = options["record"], options["rows"]
    t, p, x = 298.15, 1e5, [0.92, 0.04, 0.04]
    reference = model.reference(t, p, solvent_fractions=[1., 0., 0.])
    result = reference.osmotic_pressure(x=x, solvent="water")
    assert result.value is None and result.candidate and result.candidate.residual_j_per_mol > 0.
    assert result.candidate.projected_error_pa > result.candidate.pressure_tolerance_pa
    if result.status == OsmoticPressureStatus.NoCrossing:
        assert result.lower and result.upper and result.lower.pure.requested_pressure == 1.
        assert 0 < result.lower.residual_j_per_mol < result.upper.residual_j_per_mol
        cause = r"(?i)no[_ ]?crossing"
    else:
        # On platforms where the 1 Pa trial falls between representable densities,
        # require the measured closure miss and adjacent-density witness.
        trial = result.trial_closure
        assert result.status == OsmoticPressureStatus.Unresolved and result.trial_pressure_pa == 1.
        assert trial and trial.witness and trial.relative_residual > trial.relative_tolerance
        assert trial.witness.lower_residual_pa * trial.witness.upper_residual_pa < 0.
        cause = r"(?i)unresolved"
    cv = reference.osmotic_pressure_constant_volume(x=x, solvent="water")
    activity = reference.solvent_activity(x=x).solvent_activity
    assert cv is not None and cv > p and activity is not None and 0 < activity < 1
    q = [t, p, *(2 * fraction for fraction in x)]
    evidence.observe("asl-slice8/one-bar/native", status=str(result.status),
                     projected_error_pa=result.candidate.projected_error_pa,
                     pressure_tolerance_pa=result.candidate.pressure_tolerance_pa,
                     osmotic_pressure_constant_volume=cv, ln_solvent_activity=math.log(activity))
    before = [property_fgh(text, q, rows[name], 2) for name in OSMOTIC_ROWS[1:]]
    with pytest.raises(RuntimeError, match=cause):
        property_fgh(text, q, rows[OSMOTIC_ROWS[0]], 2)
    for name, native, initial in zip(OSMOTIC_ROWS[1:], (cv, math.log(activity)), before, strict=True):
        value_after, g, h = property_fgh(text, q, rows[name], 2)
        same(evidence, f"asl-slice8/one-bar/{name}", value_after, native, atol=1e-12, rtol=1e-10)
        for got, want in zip((value_after, g, h), initial, strict=True):
            assert np.isfinite(got).all()
            np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("tight", [False, True], ids=["vapor-only", "chemical-closure"])
def test_slice8_distinguishes_exact_pressure_refusals(tight: bool) -> None:
    # Exercise the two other native refusals independently of one-bar density resolution.
    model = Mixture(charged("Born").parameters,
                    solver_options={"EQUILIBRIUM_ROW_RESIDUAL": math.ulp(1.)**2} if tight else None)
    t, p, x = (298.15, 5e7, [0.92, 0.04, 0.04]) if tight else (650., 100., [1., 0., 0.])
    result = model.reference(t, p, solvent_fractions=[1., 0., 0.]).osmotic_pressure(x=x, solvent="water")
    assert result.value is None
    if tight:
        assert result.status == OsmoticPressureStatus.Unresolved and result.candidate
        assert abs(result.candidate.residual_j_per_mol) > result.chemical_tolerance_j_per_mol
        assert result.osmotic_pressure_constant_volume is not None
        status = r"(?i)unresolved"
    else:
        assert result.status == OsmoticPressureStatus.PressureLimit
        assert result.pure_at_solution_pressure and result.pure_at_solution_pressure.density_branch_mismatch
        assert result.osmotic_pressure_constant_volume is None
        status = r"(?i)pressure_?limit"
    options = slice8_options(model, solvent="water")
    with pytest.raises(RuntimeError, match=status):
        property_fgh(options["record"], [t, p, *x], options["rows"]["osmotic_pressure"], 0)


def test_slice8_rows_coexist_with_halite_and_v5_reads(evidence: Any) -> None:
    model, legacy, solid, neutral_reference = halite()
    t, p = 298.15, 1e5
    result = solve_equilibrium(model, halite_in_water(10., temperature=t, pressure=p))
    assert result.success and result.solid_amounts[0] > 0., result.message
    x = result.mole_fractions[:3]
    q = [t, p, *(2 * fraction for fraction in x), *model.active_parameter_values]
    options = slice8_options(model, solids=(solid,), neutral_reference=neutral_reference, solvent="water")
    text, rows = options["record"], options["rows"]
    solid_row, ln_phi = rows["first_solid"], rows["first_ln_fugacity_coefficient"]
    for row in (rows["density"], ln_phi, ln_phi + 1, ln_phi + 2, solid_row):
        for actual, old in zip(property_fgh(text, q, row, 2), property_fgh(legacy, q, row, 2), strict=True):
            np.testing.assert_array_equal(actual, old)
    saturation = sum(math.log(x[i]) + property_fgh(text, q, ln_phi + i, 0)[0] for i in (1, 2))
    same(evidence, "asl-slice8/halite/saturation", property_fgh(text, q, solid_row, 0)[0], saturation,
         atol=1e-10, rtol=0.)
    reference = model.reference(t, p, solvent_fractions=[1., 0., 0.])
    cv = reference.osmotic_pressure_constant_volume(x=x, solvent="water")
    activity = reference.solvent_activity(x=x).solvent_activity
    state = model.state(t, P=p, x=x, phase="liquid", derived_properties=True)
    assert activity is not None and cv is not None
    for name, native in zip((*OSMOTIC_ROWS[1:], "compressibility_factor"),
                            (cv, math.log(activity), state.compressibility_factor), strict=True):
        actual = property_fgh(text, q, rows[name], 0)[0]
        same(evidence, f"asl-slice8/halite/{name}", actual, native, atol=1e-12, rtol=1e-10)


def test_combined_polar_fitted_record_and_asl() -> None:
    """A7. Both polar columns on a pair with a genuine dispersion law."""
    from tests.eos.test_multipole_mixtures import GROSS, STRICT, modified_binary

    start, target = (Parameters.from_mapping(modified_binary(*v)) for v in ((0., 0.), (.08, -.04)))
    assert start._document is not None and target._document is not None
    written = _core.fitted_document(start._document, target._native)
    assert written.dipole_chain_policy == STRICT and entries(written) == entries(target._document)
    active = [regression.active_parameter(target, family, GROSS) for family in ("k_ij_qq", "k_ij_mu_q")]
    model = Mixture(target, active_parameters=active)
    text = property_asl_record(model)
    assert STRICT in text
    t, p, x = 330., 1e6, [.7, .3]
    value, grad, hess = property_fgh(text, [t, p, *x, *model.active_parameter_values], 0, 2, "vapor")
    directions = [PressureActionDirection(0., 0., [0., 0.], [ParameterActionDirection(a.family, a.indices, 1.)])
                  for a in active]
    for i, di in enumerate(directions):
        for j, dj in enumerate(directions[:i+1]):
            direct = model.pressure_actions(t, p, x=x, phase="vapor", observables=[], directions=[di, dj])
            assert direct.molar_density is not None and direct.density_mixed_action is not None
            assert value.hex() == direct.molar_density.hex()
            assert grad[4+i] != 0. and grad[4+i].hex() == direct.density_action[0].hex()
            assert hess[4+i, 4+j] != 0. and hess[4+i, 4+j].hex() == direct.density_mixed_action.hex()


def test_asl_record_canonical_hexfloat() -> None:
    """ASL hexfloat encoding is CRT-independent across zeros, normals, and subnormals."""
    base = charged("NaCl")
    assert base.parameters._document is not None
    subnormal_min = math.nextafter(0.0, 1.0)
    subnormal_max = math.nextafter(2.0**-1022, 0.0)
    for k_ij, expected in (
        (0.0, "6:0x0p+0,"),
        (-0.0, "7:-0x0p+0,"),
        (1.0, "6:0x1p+0,"),
        (subnormal_min, "23:0x0.0000000000001p-1022,"),
        (-subnormal_min, "24:-0x0.0000000000001p-1022,"),
        (subnormal_max, "23:0x0.fffffffffffffp-1022,"),
    ):
        doc = changed(base.parameters._document, {"pair/sodium-cation/water/k_ij": k_ij})
        fitted = regression.fitted_parameters(
            base.parameters, cast(regression.FitResult, SimpleNamespace(parameters=_core.build_parameters(doc)))
        )
        wire = property_asl_record(Mixture(fitted))
        assert f"29:pair/sodium-cation/water/k_ij,4:k_ij,1:2,1:1,1:0,{expected}" in wire


@pytest.mark.parametrize("work", ["direct-gas-safe", "c1-shell"])
def test_local_field_weight_curvature(work: str, evidence: Any) -> None:
    from tests.eos.test_local_field import P, T, V, X, field_document

    family = ParameterFamily.BornDiameter
    form = IdealPolynomial([30., 0.], 300., 1000., 50.)
    model = Mixture(Parameters.from_mapping(field_document(work=work)), thermochemistry=record(form, form, form),
                    active_parameters=[ActiveParameter(family, (1,))])
    text = property_asl_record(model)
    u = np.array([1., 0., 0.])
    zero = [0.]*3
    axes = [PressureActionDirection(10., 0., zero), PressureActionDirection(0., 1e7, zero),
            PressureActionDirection(0., 0., V.tolist()), PressureActionDirection(0., 0., (u-X).tolist()),
            PressureActionDirection(0., 0., zero, [ParameterActionDirection(family, [1], 1.)])]
    observables = [PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient]
    state = model.state(T, P=P, x=X.tolist(), phase="liquid")

    def action(*indices: int) -> Any:
        batch = model.pressure_actions(T, P, x=X.tolist(), phase="liquid", directions=[axes[i] for i in indices],
                                       observables=observables, anchor=state)
        density = batch.density_action[0] if len(indices) == 1 else batch.density_mixed_action
        return np.array([density, *(r.action for r in batch.results)], dtype=float)

    first = [action(i) for i in range(5)]
    assert first[4][0] != 0 and np.any(np.abs(first[2]) > 1e-10)
    second = {(i, j): action(i, j) for i in range(5) for j in range(i, 5)}
    expected = model.pressure_actions(T, P, x=X.tolist(), phase="liquid", directions=[], observables=observables)
    values = [expected.molar_density, *(r.value for r in expected.results)]
    errors = []
    for scale in (1., 2.):
        directions = np.array([[10., 0., *zero, 0.], [0., 1e7, *zero, 0.], [0., 0., *V, 0.],
                               [0., 0., *u, 0.], [0., 0., *zero, 1.]])
        for row, reference in enumerate(values):
            f, g, h = property_fgh(text, [T, P, *(scale*X), *model.active_parameter_values], row, 2)
            assert f == pytest.approx(reference, rel=1e-10, abs=1e-10)
            for i, d in enumerate(directions):
                expected_g = first[i][row] / (scale if i in (2, 3) else 1.)
                assert g @ d == pytest.approx(expected_g, rel=1e-10, abs=1e-10)
                for j in range(i, 5):
                    curvature = first[2][row] if (i, j) == (2, 3) else 2*first[3][row] if i == j == 3 else 0.
                    exact = (second[i, j][row] - curvature) / scale**(int(i in (2, 3)) + int(j in (2, 3)))
                    measured = d @ h @ directions[j]
                    errors.append([abs(measured-exact), abs(measured-exact)/max(1., abs(exact))])
                    assert measured == pytest.approx(exact, rel=1e-10, abs=1e-10)
    evidence.observe(f"local-field-ASL-{work}", max_absolute_and_scaled=np.max(errors, axis=0).tolist(),
                     omitted_mixed_curvature=first[2].tolist(), density_per_angstrom=first[4][0])


def test_local_field_ordered_pair_asl() -> None:
    from tests.eos.test_local_field import IONS, MIXED, P, T, field_document

    form = IdealPolynomial([30., 0.], 300., 1000., 50.)
    parent = field_document(MIXED, common=True)
    pair = next(p for p in parent["pairs"] if p["coefficients"][0]["family"] == "local_field_cross_even")
    for names in (MIXED, MIXED[::-1], (*MIXED, *IONS), (*MIXED, *IONS)[::-1]):
        x = [{"water": .69, "ethanol": .27}.get(name, .02) if len(names) == 4 else
             {"water": .73, "ethanol": .27}[name] for name in names]
        model = Mixture(Parameters.from_mapping(parent, components=names), thermochemistry=record(*([form]*len(names))))
        native = model.pressure_actions(T, P, x=x, phase="liquid", directions=[PressureActionDirection(1., 0., [0.]*len(names))],
            observables=[PropertyObservable.TotalEnthalpy, PropertyObservable.LogFugacityCoefficient])
        text = property_asl_record(model)
        for row, (value0, derivative) in enumerate([(native.molar_density, native.density_action[0]),
                                                    *((r.value, r.action) for r in native.results)]):
            value1, gradient, _ = property_fgh(text, [T, P, *x], row, 1)
            assert value1 == pytest.approx(value0, rel=1e-10, abs=1e-10)
            assert gradient[0] == pytest.approx(derivative, rel=1e-10, abs=1e-10)
        pair["component_id_a"], pair["component_id_b"] = pair["component_id_b"], pair["component_id_a"]
        pair["coefficients"][1]["value"]["magnitude"] *= -1


@pytest.mark.parametrize("names", [("water",), ("water", "ethanol")])
@pytest.mark.parametrize("common", [False, True])
@pytest.mark.parametrize("d2", [False, True])
def test_local_field_neutral_pressure_callback(names: tuple[str, ...], common: bool, d2: bool) -> None:
    from tests.eos.test_local_field import P, T, field_document

    form = IdealPolynomial([30., 0.], 300., 1000., 50.)
    explicit = field_document(names, ions=False, common=common, d2=d2)
    parent = field_document(names, common=common, d2=d2, work="c1-shell")
    neutral = Pure if len(names) == 1 else Mixture
    thermo = record(*([form]*len(names)))
    selected = neutral(Parameters.from_mapping(parent, components=names), thermochemistry=thermo)
    declared = neutral(Parameters.from_mapping(explicit), thermochemistry=thermo)
    ionic = Mixture(Parameters.from_mapping(parent), thermochemistry=record(*([form]*(len(names)+2))))
    x = [1.] if len(names) == 1 else [.73, .27]
    reference = ionic.pressure_actions(T, P, x=[*x,0.,0.], phase="liquid", observables=[PropertyObservable.TotalEnthalpy],
                                       directions=[PressureActionDirection(10., 0., [0.]*(len(names)+2))])
    for model in (selected, declared):
        text = property_asl_record(model)
        for row, expected in enumerate([(reference.molar_density, reference.density_action[0]),
                                        (reference.results[0].value, reference.results[0].action)]):
            value0, gradient, _ = property_fgh(text, [T, P, *x], row, 1)
            assert value0 == pytest.approx(expected[0], rel=1e-10, abs=1e-10)
            assert 10*gradient[0] == pytest.approx(expected[1], rel=1e-10, abs=1e-10)


@pytest.mark.parametrize("law", ["ion-fraction-suppression", "density-temperature", "local-field-density-ion-suppression"])
def test_bulk_permittivity_pressure_actions(law: str, evidence: Any) -> None:
    from tests.eos.test_local_field import field_document
    from tests.eos.test_permittivity_forms import _document as selection

    independent = law == "ion-fraction-suppression"
    if independent:
        doc = selection(law)
        water = next(c for c in doc["correlations"] if c["family"] == "relative_permittivity" and c["component_id"] == "water")
        water.update(form="constant-plus-polynomial-in-temperature",
                     reference_temperature=dict(magnitude=300., unit="kelvin"),
                     terms=[dict(power=1, coefficient=dict(identity="water/slope", value=dict(magnitude=-0.3, unit="1 / kelvin"))),
                            dict(power=2, coefficient=dict(identity="water/quadratic", value=dict(magnitude=0.001, unit="1 / kelvin ** 2")))])
        family, field, step = ParameterFamily.PermittivityTermCoefficient, "permittivity_term_coefficient", 0.02
    elif law == "density-temperature":
        doc = selection(law)
        family, field, step = ParameterFamily.DielectricTemperature, "dielectric_temperature", 4.
    else:
        doc = field_document()
        family, field, step = ParameterFamily.DispersionEnergyOverK, "dispersion_energy_over_k", 4.
    source = Parameters.from_mapping(doc, components=BRINE)
    model = Mixture(source, active_parameters=[ActiveParameter(family, (0,))])
    original = source._document
    assert original is not None
    identity = next(e.identity for e in _core.ParameterDocument(original).entries if e.field == field and e.index[0] == 0)

    @cache
    def sample(point: tuple[float, ...]) -> np.ndarray:
        t, p, *weights, theta = point
        document = changed(_core.ParameterDocument(original), {identity: theta})
        fresh = Mixture(Parameters(_core.build_parameters(document), source.component_ids, source.site_ids))
        x = [w / sum(weights) for w in weights]
        state = fresh.state(t, P=p, x=x, phase="liquid")
        eps = state.bulk_relative_permittivity
        action = fresh.pressure_actions(t, p, x=x, phase="liquid", anchor=state,
                                        observables=[PropertyObservable.BulkRelativePermittivity],
                                        directions=[PressureActionDirection(0., 1., [0.] * 3)]).results[0].action
        assert action is not None
        return np.array([[eps], [abs(action) * liquid_pressure_error(state) + 1e-12 * eps]])

    q = np.array([298.15, 5e7, 1.84, 0.08, 0.08, *model.active_parameter_values])
    unit = np.eye(len(q))
    axes = {"T": 4 * unit[0], "weight": 0.012 * (unit[3] + unit[4]), "theta": step * unit[-1]}
    patterns: list[tuple[str, ...]] = [("T", "T"), ("T", "theta"), ("T", "weight"), ("weight", "weight"), ("weight", "theta")]
    if not independent:
        axes["P"] = 4e6 * unit[1]
        patterns.extend([("P", "P"), ("T", "P"), ("P", "theta")])
    patterns.extend((a,) for a in axes)
    options = slice8_options(model)
    row, text = options["rows"]["bulk_relative_permittivity"], options["record"]
    v, g, h = property_fgh(text, q, row, 2)
    first = PropertyExternalFunction(library=str(asl_library()), function="epcsaft_pressure_property_first_order")
    args = [*q, text, str(row), "0"]
    value_first, gradient_first, hessian_first = first._evaluate(args, [False] * len(args), 2)
    assert v == value_first
    np.testing.assert_array_equal(g, gradient_first[:len(q)])
    assert np.isnan(hessian_first[:len(q) * (len(q) + 1) // 2]).all()
    if independent:
        assert g[1] == 0 and (h[1] == 0).all()
    expected, floor = sample(tuple(q))[:, 0]
    same(evidence, f"permittivity/{law}/value", v, expected, atol=floor, rtol=0.)
    for directions, ladder, allowance in slice8_stencils(sample, q, axes, 0, evidence, law, patterns):
        a = axes[directions[0]]
        exact = float(g @ a) if len(directions) == 1 else float(a @ h @ axes[directions[1]])
        same(evidence, f"permittivity/{law}/{'/'.join(directions)}", exact, ladder[-1, 0], atol=allowance, rtol=0.)
