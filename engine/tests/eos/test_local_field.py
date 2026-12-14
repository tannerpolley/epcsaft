"""#598. Manufactured local-field declarations on the Figiel reference geometry."""
from __future__ import annotations

from copy import deepcopy
from itertools import permutations
from typing import Any, cast

import numpy as np
import pytest

from epcsaft import ActiveParameter, Mixture, ParameterFamily, Parameters, Pure
from epcsaft.eos import ParameterError, PressureActionDirection, PropertyObservable
from epcsaft.parameters import document_mapping, parameter_document
from tests.packets import PACKETS

IONS = ("sodium-cation", "chloride-anion")
WATER = ("water",)
MIXED = ("water", "ethanol")
T, P = 298.15, 1e5
X = np.array([.96, .02, .02])
V = np.array([-.02, .01, .01])


def coefficient(owner: str, family: str, value: float, unit: str = "dimensionless") -> dict[str, Any]:
    return dict(identity=f"{owner}/{family}", family=family, value=dict(magnitude=value, unit=unit))


def field_document(solvents: tuple[str, ...] = WATER, *, ions: bool = True, common: bool = False,
                   d2: bool = True, work: str = "direct-gas-safe") -> dict[str, Any]:
    names = (*solvents, *IONS) if ions else solvents
    doc = cast(dict[str, Any], parameter_document(PACKETS, [("figiel-2025-reference-electrolytes/4", names)]))
    forms = {f["kind"]: f for f in doc["model_families"]}
    forms["permittivity"].update(choice="local-field-density" + ("-ion-suppression" if d2 else ""),
                                 local_field_reduction="common-reduced-density" if common else "partial-density")
    charge = forms["electrolyte"]
    del charge["c_shell"], charge["c_dielectric"]
    if ions:
        charge.update(born_work_form=work)
    else:
        del charge["ionic_dispersion"]
        charge.update(choice="none")
    doc["model_coefficients"] = []
    doc["correlations"] = [c for c in doc["correlations"] if c["family"] != "relative_permittivity"]
    for component in doc["components"]:
        name = component["component_id"]
        water, alcohol = name == "water", name == "ethanol"
        component["fixed"]["local_field_orientation_law"] = "iapws-r8-97" if water else "log-reduced-density" if alcohol else "none"
        values = [c for c in component["coefficients"] if c["family"] != "solvation_factor"]
        component["coefficients"] = values
        values.append(coefficient(name, "local_field_polarizability", 1.636e-40 if water else 5.68e-40 if alcohol else 0,
                                  "coulomb ** 2 * meter ** 2 / joule"))
        if name in solvents:
            values.append(coefficient(name, "local_field_dipole", 6.138e-30 if water else 5.6e-30, "coulomb * meter"))
            if common or alcohol:
                values.append(coefficient(name, "local_field_reducing_volume", 1/(55.34 if water else 17.0551), "liter / mole"))
            if alcohol:
                values.extend(coefficient(name, f"local_field_{key}", value) for key, value in zip("bde", (1.1, .1, -.03)))
                values.append(coefficient(name, "local_field_reference_temperature", T, "kelvin"))
    if common and len(solvents) == 2:
        doc["pairs"].append(dict(component_id_a="water", component_id_b="ethanol", coefficients=[
            coefficient("wa", "local_field_cross_even", -.04606), coefficient("wa", "local_field_cross_odd", -.20213)]))
    if ions:
        if work == "c1-shell":
            doc["model_coefficients"].append(coefficient("global", "born_shell_dielectric_fraction", .1))
        for s in solvents:
            for ion in IONS:
                pair = f"{s}/{ion}"
                values = []
                if d2:
                    values.append(coefficient(pair, "local_field_suppression_volume", .0804161097, "liter / mole"))
                if work == "c1-shell":
                    values.extend([coefficient(pair, "born_shell_loading_volume", .018, "liter / mole"),
                                   coefficient(pair, "born_shell_thickness", .5)])
                if values:
                    doc["pairs"].append(dict(component_id_a=s, component_id_b=ion, coefficients=values))
    return doc


@pytest.mark.parametrize("common", [False, True])
@pytest.mark.parametrize("d2", [False, True])
@pytest.mark.parametrize("names", [WATER, MIXED])
def test_neutral_selection(names: tuple[str, ...], common: bool, d2: bool) -> None:
    parent = field_document(names, common=common, d2=d2, work="c1-shell")
    explicit = field_document(names, common=common, d2=d2, ions=False)
    x = [1.] if len(names) == 1 else [.73, .27]
    neutral = Pure if len(names) == 1 else Mixture
    models = [neutral(Parameters.from_mapping(explicit)), neutral(Parameters.from_mapping(parent, components=names)),
              Mixture(Parameters.from_mapping(parent))]
    states = []
    for model in models:
        fractions = x + [0.] * (len(model.component_ids) - len(names))
        state = model.state(T, P=P, x=fractions, phase="liquid")
        assert state.pressure_density_derivative > 0 and state.pressure == pytest.approx(P, rel=1e-10)
        assert state.born == state.debye_huckel == 0
        states.append(state)
    # The regular ion-free state labels charged columns IonicInsertion.
    # Evaluate those columns on the analytical infinite-dilution reference.
    inserted = models[-1].reference(T, P, solvent_fractions=[*x, 0., 0.], ions=IONS, stoichiometry=(1,1))
    assert np.isfinite(inserted.log_fugacity).all()
    for state in states[1:]:
        assert state.molar_density == pytest.approx(states[0].molar_density, rel=1e-10)
        assert state.bulk_relative_permittivity == pytest.approx(states[0].bulk_relative_permittivity, rel=1e-10)
        assert state.pressure_density_derivative == pytest.approx(states[0].pressure_density_derivative, rel=1e-10)


def test_ordered_pairs_and_optical_isolation() -> None:
    doc = field_document(MIXED, common=True)
    pair = next(p for p in doc["pairs"] if p["coefficients"][0]["family"] == "local_field_cross_even")
    ids = (*MIXED, *IONS)

    def result(order: tuple[str, ...]) -> tuple[Any, Any]:
        params = Parameters.from_mapping(doc, components=order)
        model = Mixture(params)
        state = model.state(T, rho=40000., x=dict(zip(ids, [.69, .27, .02, .02], strict=True)))
        canonical = next(p for p in cast(Any, document_mapping(params))["pairs"]
                         if p["coefficients"][0]["family"] == "local_field_cross_even")
        return state, canonical

    base, original = result(ids)
    rev, remapped = result(ids[::-1])
    assert original == remapped and original["component_id_a"] == "ethanol"
    assert base.bulk_relative_permittivity.hex() == rev.bulk_relative_permittivity.hex()
    np.testing.assert_allclose(base.log_fugacity_coefficient, rev.log_fugacity_coefficient[::-1], rtol=1e-10, atol=1e-10)
    pair["component_id_a"], pair["component_id_b"] = "ethanol", "water"
    changed, _ = result(ids)
    assert changed.bulk_relative_permittivity > base.bulk_relative_permittivity
    pair["coefficients"][1]["value"]["magnitude"] *= -1
    restored, canonical = result(ids)
    assert canonical == original and restored.bulk_relative_permittivity.hex() == base.bulk_relative_permittivity.hex()
    doc["model_families"].append(dict(kind="polar", choice="dipole-dipole"))
    for c in doc["components"]:
        name = c["component_id"]
        c["coefficients"].extend([coefficient(name, "dipole_moment", 1. if name == "water" else 0., "debye"),
                                  coefficient(name, "dipole_count", 1. if name == "water" else 0.)])
    polar, _ = result(ids)
    assert polar.dipolar != 0 and polar.bulk_relative_permittivity == base.bulk_relative_permittivity


@pytest.mark.parametrize("family", [ParameterFamily.BornCDielectric, ParameterFamily.IonicRegionRelativePermittivity,
                                    ParameterFamily.IonSuppressionCoefficient, ParameterFamily.DielectricVolume,
                                    ParameterFamily.DielectricTemperature])
def test_legacy_active_refusal(family: ParameterFamily) -> None:
    with pytest.raises(ParameterError, match="unconsumed"):
        Mixture(Parameters.from_mapping(field_document()), active_parameters=[ActiveParameter(family, (0,))])


def test_malformed_local_field_declarations() -> None:
    doc = field_document(MIXED, common=True, work="c1-shell")
    for defect in ("legacy", "law", "unit", "cross", "negative", "duplicate", "unknown", "missing", "shell", "fraction", "inactive"):
        bad = deepcopy(doc)
        water = bad["components"][0]
        pair = bad["pairs"][-1]
        match defect:
            case "legacy":
                next(f for f in bad["model_families"] if f["kind"] == "electrolyte")["c_shell"] = 0.
            case "law":
                del water["fixed"]["local_field_orientation_law"]
            case "unit":
                water["coefficients"][-1]["value"]["unit"] = "debye"
            case "cross":
                bad["pairs"][-5]["coefficients"].pop()
            case "negative":
                pair["coefficients"][0]["value"]["magnitude"] = -1.
            case "duplicate":
                bad["pairs"].append({**pair, "component_id_a": pair["component_id_b"], "component_id_b": pair["component_id_a"]})
            case "unknown":
                pair["component_id_a"] = "unknown"
            case "missing":
                pair["coefficients"].pop(0)
            case "shell":
                pair["coefficients"].pop()
            case "fraction":
                bad["model_coefficients"][0]["value"]["magnitude"] = 1.01
            case "inactive":
                bad["model_coefficients"].append(coefficient("bad", "ionic_region_relative_permittivity", 8.))
        with pytest.raises(ParameterError):
            Mixture(Parameters.from_mapping(bad))
    model = Mixture(Parameters.from_mapping(doc))
    with pytest.raises((ValueError, RuntimeError), match="228"):
        model.state(228., rho=1., x=[.7,.26,.02,.02])


@pytest.mark.parametrize("work", ["direct-gas-safe", "c1-shell"])
def test_mixed_third_actions(work: str, evidence: Any) -> None:
    model = Mixture(Parameters.from_mapping(field_document(work=work)))
    temperature = PressureActionDirection(10., 0., [0.]*3)
    pressure = PressureActionDirection(0., 1e7, [0.]*3)
    salt = PressureActionDirection(0., 0., V.tolist())

    def actions(s: float, directions: Any) -> Any:
        batch = model.pressure_actions(T, P, x=(X+s*V).tolist(), phase="liquid", directions=directions,
            observables=[PropertyObservable.ResidualEnthalpy, PropertyObservable.LogFugacityCoefficient])
        assert batch.density_pressure_closure and batch.density_pressure_closure.requested_tolerance_met
        return np.array([batch.density_mixed_action, *(r.action for r in batch.results)], dtype=float)

    third = [actions(0., d) for d in permutations([temperature, pressure, salt])]
    for other in third[1:]:
        np.testing.assert_allclose(other, third[0], rtol=1e-10, atol=1e-10)
    errors = []
    for h in (.32, .16, .08, .04):
        a, b, c, d = (actions(k*h, [temperature, pressure]) for k in (-2, -1, 1, 2))
        errors.append(np.abs((a-8*b+8*c-d)/(12*h)-third[0]))
    relative = np.array(errors)/np.abs(third[0])
    evidence.observe(f"local-field-third-{work}", exact=third[0].tolist(), relative=relative.tolist())
    assert np.isfinite(relative).all()
    assert np.all(relative[-1] < relative[-2]/8) and np.all(relative[-2] < relative[-3]/8)
    assert np.all(relative[-1] <= np.maximum(relative[-2]/12, 1e-10))


def test_odd_override_orientation(tmp_path: Any) -> None:
    import json

    doc = field_document(MIXED, common=True)
    path = tmp_path / "fixture/parameters/parameters.json"
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(doc))
    selected = [("fixture", MIXED)]
    canonical = []
    for order, value in [(MIXED, .3), (MIXED[::-1], -.3)]:
        params = Parameters.from_packets(tmp_path, selected, local_field_cross_odd={order: value})
        pair = next(p for p in cast(Any, document_mapping(params))["pairs"]
                    if any(c["family"] == "local_field_cross_odd" for c in p["coefficients"]))
        odd = next(c for c in pair["coefficients"] if c["family"] == "local_field_cross_odd")
        assert odd["value"]["magnitude"] == -.3 and odd["identity"] == "wa/local_field_cross_odd"
        canonical.append(pair)
    assert canonical[0] == canonical[1]
    with pytest.raises(ParameterError, match="duplicate"):
        Parameters.from_packets(tmp_path, selected, local_field_cross_odd={MIXED: .3, MIXED[::-1]: -.3})


@pytest.mark.parametrize("choice", ["ion-fraction-suppression", "density-temperature", "dipolar-perturbation"])
def test_legacy_document_bitwise_replay(choice: str) -> None:
    from tests.eos.test_permittivity_forms import COMPONENTS, _document

    parameters = Parameters.from_mapping(_document(choice), components=COMPONENTS)
    rebuilt = Parameters.from_mapping(document_mapping(parameters), components=COMPONENTS)
    for density in (10., 55000.):
        before, after = [Mixture(p).state(T, rho=density, x=X.tolist()) for p in (parameters, rebuilt)]
        for name in ("bulk_relative_permittivity", "pressure", "residual_helmholtz", "debye_huckel", "born"):
            assert getattr(before, name).hex() == getattr(after, name).hex()


def test_pure_endpoints_and_law_identity() -> None:
    import json

    doc = field_document(MIXED, ions=False, common=True)
    mixture = Mixture(Parameters.from_mapping(doc))
    partial = Mixture(Parameters.from_mapping(field_document(MIXED, ions=False)))
    renamed = Mixture(Parameters.from_mapping(json.loads(json.dumps(doc).replace("water", "neutral-A").replace("ethanol", "neutral-B"))))
    for x in ([1.,0.], [0.,1.], [.73,.27]):
        values = [m.state(T, rho=12000., x=x).bulk_relative_permittivity for m in (mixture, partial, renamed)]
        assert values[0] == values[2]
        if min(x) == 0:
            assert values[0] == pytest.approx(values[1], rel=1e-12)
        else:
            assert abs(values[0] - values[1]) > 1e-3


def test_local_field_domain_on_replay() -> None:
    doc = field_document(ions=False)
    optical = next(c for c in doc["components"][0]["coefficients"] if c["family"] == "local_field_polarizability")
    # This input makes B exactly one at 1 mol/m³ in the Engine convention.
    optical["value"]["magnitude"] = 3*8.8541878128e-12/6.02214076e23
    model = Pure(Parameters.from_mapping(doc))
    assert model.state(T, rho=.5).bulk_relative_permittivity > 1
    with pytest.raises((ValueError, RuntimeError), match="local-field B"):
        model.state(T, rho=1.)
    assert model.state(T, rho=.5).bulk_relative_permittivity > 1
    doc = field_document(ions=False)
    doc["correlations"][0]["constant"]["value"]["magnitude"] = 2.5
    model = Pure(Parameters.from_mapping(doc))
    assert model.state(T, rho=55000.).bulk_relative_permittivity > 1
    with pytest.raises((ValueError, RuntimeError), match="orientation factor"):
        model.state(T, rho=110000.)


def test_incompatible_born_and_electrolyte_inputs() -> None:
    doc = field_document()
    family = next(f for f in doc["model_families"] if f["kind"] == "electrolyte")
    del family["born_work_form"]
    with pytest.raises(ParameterError, match="born_work_form"):
        Parameters.from_mapping(doc)
    family["choice"] = "none"
    del family["ionic_dispersion"]
    for component in doc["components"]:
        component["coefficients"] = [c for c in component["coefficients"] if c["family"] != "born_diameter"]
    with pytest.raises(ParameterError, match="electrolyte"):
        Parameters.from_mapping(doc)
    legacy = cast(dict[str, Any], parameter_document(PACKETS, [("figiel-2025-reference-electrolytes/4", (*WATER, *IONS))]))
    legacy["model_coefficients"] = [c for c in legacy["model_coefficients"] if c["family"] != "ionic_region_relative_permittivity"]
    with pytest.raises(ParameterError, match="ionic_region_relative_permittivity"):
        Parameters.from_mapping(legacy)
