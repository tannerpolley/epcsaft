"""Original synthetic transport records. Numerical references use the Rust Engine."""
from copy import deepcopy
from itertools import combinations, permutations
import math
import warnings
from typing import Any

import numpy as np
import pytest

from epcsaft import (
    ActiveParameter, DensityActionDirection as Density, GAS_CONSTANT_J_PER_MOL_K as R,
    Mixture, ParameterError, ParameterFamily as F, Parameters, PressureActionDirection as Pressure,
    PropertyActionStatus as Status, PropertyObservable as O, Pure, StatePoint, _core,
)
from epcsaft.eos import ParameterActionDirection as Delta, property_asl_record
from epcsaft.parameters import document_mapping


def document(molecules: list[tuple[float, float, float, float]] | None = None) -> dict[str, Any]:
    components = []
    for i, (m, size, energy, mass) in enumerate(molecules or [(3., 3.7, 200., 45.), (1., 3.1, 150., 19.)]):
        name = f"c{i}"
        components.append(dict(component_id=name, fixed={
            "charge_number": {"value": dict(magnitude=0, unit="elementary-charge")},
            "molar_mass": {"value": dict(magnitude=mass, unit="gram / mole")},
        }, coefficients=[dict(family=key, identity=f"{name}/{key}", value=dict(magnitude=v, unit=unit))
                         for key, v, unit in (("segment_count", m, "dimensionless"),
                                              ("segment_diameter", size, "angstrom"),
                                              ("dispersion_energy_over_k", energy, "kelvin"))]))
    return dict(schema="epcsaft.parameters", schema_version=1, components=components,
                model_families=[dict(kind=k, choice="pc-saft" if k == "base" else "none")
                                for k in ("base", "association", "electrolyte", "permittivity")],
                pairs=[dict(component_id_a=f"c{i}", component_id_b=f"c{j}", coefficients=[
                    dict(family="k_ij", identity=f"{i}/{j}/k", value=dict(magnitude=0., unit="dimensionless"))])
                       for i, j in combinations(range(len(components)), 2)])


def row(fingerprint: str, ids: list[str], form: str, **slots: float) -> dict[str, Any]:
    result: dict[str, Any] = dict(source_id="synthetic", locator="test", domain="unknown", eos_basis="pc-saft",
                                  eos_fingerprint=fingerprint, components=ids, form=form,
                                  coefficients={k: dict(magnitude=v, unit="J*m**5/mol**2" if k == "c" and
                                                       form in ("geometric", "explicit_pairs") else "dimensionless")
                                                for k, v in slots.items()})
    if form == "internal_switch":
        result["mixture_rule"] = "R6.B2_122_common"
    return result


def declared() -> dict[str, Any]:
    d = document()
    h = Parameters.from_mapping(d).eos_fingerprint
    d["transport"] = [row(h, [f"c{i}"], f, A=0.1+i/10, B=-0.25-i, C=0.09, D=-0.02)
                      for f in ("internal_switch", "molecular_cubic") for i in range(2)]
    d["transport"].append(row(h, ["c0"], "self_five_term", A=-0.45, B=0.2, C=0.1, D4=0.15, E8=0.3))
    return d


def same(a: float | None, b: float | None, natural: float | None) -> None:
    assert a is not None and b is not None and natural is not None
    assert math.isfinite(a) and math.isfinite(b)
    assert abs(a-b) <= max(1e-12*natural, 1e-10*max(abs(a), abs(b))), (a, b)


def test_ordered_and_reciprocal_slots() -> None:
    d = document([(2., 3., 180., 21.)]*3)
    h = Parameters.from_mapping(d).eos_fingerprint
    d["transport"] = [row(h, [a, b], "binary_entropy", alpha2=i+1., alpha3=0.)
                      for i, (a, b) in enumerate(permutations(("c0", "c1", "c2"), 2))]
    d["transport"].extend([row(h, ["c0", "c2"], "binary_entropy", xi=0.),
                           row(h, ["c2"], "binary_entropy", alpha2=5., alpha3=6.)])
    d["influence"] = [row(h, [i], "explicit_pairs", c=1e-20) for i in ("c0", "c1", "c2")]
    d["influence"].append(row(h, ["c0", "c2"], "explicit_pairs", beta=0.1))
    p = Parameters.from_mapping(d, components=["c2", "c0"])
    assert document_mapping(p) == d
    active = [ActiveParameter(f, [i]) for f, i in ((F.BinaryDiffusion, 0), (F.BinaryDiffusion, 2),
              (F.BinaryDiffusion, 5), (F.BinaryCorrection, 0), (F.InfluenceCorrection, 0))]
    m = Mixture(p, active_parameters=active)
    assert m.active_parameter_values == [2., 5., 6., 0., 0.1]
    wire = property_asl_record(m)
    assert "epcsaft.asl.property.v6" in wire
    from tests.eos.test_asl_property_record import property_fgh
    values = [320., 1e5, 0.5, 1.5, *m.active_parameter_values]
    density, gradient, _ = property_fgh(wire, values, 0, 1, "vapor")
    same(density, m.state(320., P=1e5, x=[0.25, 0.75], phase="vapor").molar_density, density)
    assert all(g == 0. for g in gradient[4:])
    assert p._document is not None
    entries = p._document.entries
    assert [e.index for e in entries if e.field.endswith("alpha2")] == [[1, 0], [0, 1], [0]]
    for kind, field in (("influence", "beta"), ("transport", "xi")):
        conflict = deepcopy(d)
        conflict[kind].append(row(h, ["c2", "c0"], "explicit_pairs" if field == "beta" else "binary_entropy", **{field: 0.3}))
        with pytest.raises(ParameterError):
            Parameters.from_mapping(conflict)


def test_admission_and_missing_support() -> None:
    for edit in ("source", "missing", "unit", "duplicate", "nonfinite", "partner", "rule"):
        d = declared()
        r = d["transport"][0]
        if edit == "source":
            d["components"][0]["coefficients"][0]["value"]["magnitude"] += 0.01
        elif edit == "missing":
            del r["coefficients"]["D"]
        elif edit == "unit":
            r["coefficients"]["A"]["unit"] = "kelvin"
        elif edit == "duplicate":
            d["transport"].append(r)
        elif edit == "nonfinite":
            r["coefficients"]["C"]["magnitude"] = math.inf
        elif edit == "partner":
            r["components"] = ["other"]
        else:
            del r["mixture_rule"]
        with pytest.raises(ParameterError):
            Parameters.from_mapping(d)
    d = declared()
    del d["transport"][3]
    m = Mixture(Parameters.from_mapping(d))
    obs = [O.Viscosity, O.SelfDiffusion, O.ThermalConductivity, O.Pressure]
    q = m.density_actions(300., 1000., x=[1., 0.], observables=obs, directions=[Density(0., 0., [-1., 1.])]).results
    assert q[0].status == Status.MissingTransport
    assert q[0].value and q[0].action is None and "missing" in (q[0].diagnostic or "")
    assert q[1].value and q[1].action is None and q[2].value is None
    assert all(r.status == Status.Available and r.action is not None for r in q[3:])
    with pytest.raises(ParameterError, match="unbound"):
        m.density_actions(300., 1000., x=[1., 0.], observables=obs,
                          directions=[Density(0., 0., [0., 0.], [Delta(F.Viscosity, [0], 1.)])])


def test_state_and_permutation() -> None:
    d = declared()
    m = Mixture(Parameters.from_mapping(d))
    p = Pure(Parameters.from_mapping(d, components=["c0"]))
    point = StatePoint(p, temperature=300., density=2500.)
    q = p.density_actions(300., 2500., observables=[O.Viscosity, O.ThermalConductivity, O.SelfDiffusion], directions=[]).results
    assert [r.unit for r in q] == ["Pa*s", "W/(m*K)", "m^2/s"]
    assert [r.form for r in q] == ["molecular_cubic", "internal_switch", "self_five_term"]
    assert [r.value for r in q] == [point.viscosity, point.thermalConductivity, point.diffusionCoefficient]
    batch = p.states([300., 320.], rho=2500.)
    for field in ("viscosity", "thermal_conductivity", "self_diffusion"):
        assert batch.array(field)[0] == getattr(batch, field)[0] == getattr(point.state, field)
    reverse = Mixture(Parameters.from_mapping(d, components=["c1", "c0"]))
    for x in ([0.25, 0.75], [1., 0.], [0., 1.]):
        a = m.state(300., rho=2500., x=x)
        b = reverse.state(300., rho=2500., x=x[::-1])
        same(a.viscosity, b.viscosity, 1e-5)
        same(a.thermal_conductivity, b.thermal_conductivity, 0.1)
        if x[0] == 1.:
            same(a.thermal_conductivity, point.thermalConductivity, 0.1)
            same(a.viscosity, point.viscosity, 1e-5)
    duplicate = document([(3., 3.7, 200., 45.)]*2)
    h = Parameters.from_mapping(duplicate).eos_fingerprint
    duplicate["transport"] = [row(h, [name], "internal_switch", A=0.1, B=-0.25, C=0.09, D=-0.02)
                              for name in ("c0", "c1")]
    dup = Mixture(Parameters.from_mapping(duplicate))
    same(dup.state(300., rho=2500., x=[0.25, 0.75]).thermal_conductivity, point.thermalConductivity, 0.1)


def test_exact_mixed_directions(evidence: Any) -> None:
    active = [ActiveParameter(f, ix) for f, ix in ((F.Viscosity, [0]), (F.Viscosity, [1]),
              (F.SegmentCount, [0]), (F.Kij, [1, 2]), (F.ThermalConductivity, [6]))]
    model = Mixture(Parameters.from_mapping(declared()), active_parameters=active)
    x = [0.25, 0.75]
    obs = [O.Viscosity, O.ThermalConductivity]
    root = model.pressure_actions(320., 1e6, phase="vapor", x=x, observables=obs,
                                  directions=[Pressure(2., 3000., [0.02, -0.02])])
    rho = root.molar_density
    assert rho is not None
    chain = model.density_actions(320., rho, x=x, observables=obs,
                                  directions=[Density(2., root.density_action[0], [0.02, -0.02])])
    for left, right in zip(root.results, chain.results, strict=True):
        same(left.action, right.action, left.value)
    for j in (0, 1):
        delta = Delta(F.Viscosity, [j], 1.)
        first = model.density_actions(320., rho, x=x, observables=[O.Viscosity, O.ResidualEntropy],
                                      directions=[Density(0., 0., [0., 0.], [delta])]).results
        assert first[1].value is not None and first[0].value is not None
        s = first[1].value / (1.5*R)
        same(first[0].action, first[0].value*(0.25 if j == 0 else 0.5*s), first[0].value)
    changes = [Delta(F.SegmentCount, [0], 0.2), Delta(F.Kij, [1, 2], 0.1),
               Delta(F.Viscosity, [1], 0.2), Delta(F.ThermalConductivity, [6], -0.3)]
    for chart, axis in (("density", Density), ("pressure", Pressure)):
        def evaluate(t: float, directions: list[Any]) -> Any:
            if chart == "density":
                return model.density_actions(t, rho, x=x, observables=obs, directions=directions).results
            return model.pressure_actions(t, 1e6, phase="vapor", x=x, observables=obs, directions=directions).results

        a = axis(0., 0., [0.03, -0.03], changes)
        b = axis(1., 0., [0., 0.])
        for k, lower in enumerate(([], [a], [a, a]), 1):
            exact = evaluate(320., [*lower, b])
            reverse = evaluate(320., [b, *lower])
            diffs = []
            for h in (4., 2., 1.):
                plus, minus = evaluate(320.+h, lower), evaluate(320.-h, lower)
                diffs.append([(u.action-v.action if lower else u.value-v.value)/(2*h)
                              for u, v in zip(plus, minus, strict=True)])
            for i, q in enumerate(exact):
                assert q.value is not None
                # One kelvin direction and k-1 dimensionless path increments.
                action_scale = q.value / 320.
                same(q.action, reverse[i].action, action_scale)
                coarse, middle, fine = [r[i] for r in diffs]
                # Cancel the h² and h⁴ terms before roundoff dominates the smallest actions.
                extrapolated = (64*fine-20*middle+coarse)/45
                evidence.observe(f"{chart}-{i}-{k}", exact=q.action, centered=[coarse, middle, fine],
                                 relative=abs(extrapolated/q.action-1))
                assert abs(fine-middle) < abs(middle-coarse)
                same(q.action, extrapolated, action_scale)
                assert abs(extrapolated/q.action-1) <= 1e-10


@pytest.mark.parametrize("selector,family", [(13, F.ThermalConductivity), (14, F.Viscosity)])
def test_asl_live_columns(selector: int, family: F, evidence: Any) -> None:
    from epcsaft.equilibrium import NeutralReference, ReactionLogPolynomial, ReactionReference, ReferenceSourceBasis, Solid
    from tests.eos.test_asl_property_record import property_fgh

    active = [ActiveParameter(family, [0]), ActiveParameter(F.SegmentCount, [1])]
    model = Mixture(Parameters.from_mapping(declared()), active_parameters=active)
    solid = Solid("test", formula={"c1": 1.}, correlation=ReactionLogPolynomial(
        0., 50., 0., 0., 300., 200., 400., "analytic-source"),
        reference=ReactionReference(ReferenceSourceBasis.CommonMolalityInfiniteDilution, 1e5),
        molar_volume_m3_per_mol=1e-5)
    ref = NeutralReference(solvent="c0", standard_molality_mol_per_kg=1., solute_molality_ratios={"c1": 1.})
    wire = property_asl_record(model, solids=[solid._native(model)], neutral_reference=ref._native(model))
    rows = _core.property_asl_rows(model._model, 1)
    assert "epcsaft.asl.property.v6" in wire
    assert rows["joule_thomson_coefficient"] == 12
    assert rows["thermal_conductivity"] == 13 and rows["viscosity"] == 14
    assert rows["bulk_relative_permittivity"] == 15
    q = np.array([320., 1e6, 0.5, 1.5, *model.active_parameter_values])
    v, g, hess = property_fgh(wire, q, selector, 2, "vapor")
    state = model.state(320., P=1e6, x=[0.25, 0.75], phase="vapor")
    same(v, state.viscosity if selector == 14 else state.thermal_conductivity, v)
    same(property_fgh(wire, q, 13, 0, "vapor")[0], state.thermal_conductivity, 0.1)
    same(property_fgh(wire, q, rows["compressibility_factor"], 0, "vapor")[0], state.compressibility_factor, 1.)
    scale = np.array([320., 1e6, 1., 1., 1., 1.])
    errors = []
    for step in (0.002, 0.001, 0.0005):
        columns = []
        for dq in np.diag(scale*step):
            plus = property_fgh(wire, q+dq, selector, 1, "vapor")
            minus = property_fgh(wire, q-dq, selector, 1, "vapor")
            columns.append((np.r_[plus[0], plus[1]]-np.r_[minus[0], minus[1]])/(2*step))
        errors.append((np.array(columns).T-np.vstack((g, hess))*scale)*np.r_[1., scale][:, None]/v)
    richardson = (4*errors[2]-errors[1])/3
    evidence.observe(f"asl-normalized-{selector}", gradient=float(np.max(abs(richardson[0]))),
                     hessian=float(np.max(abs(richardson[1:]))))
    assert np.max(abs(errors[2])) < np.max(abs(errors[1])) < np.max(abs(errors[0]))
    # Truncation after extrapolation is estimated independently in each column.
    uncertainty = abs((4*errors[1]-errors[0])/3-richardson)/15 + 64*np.finfo(float).eps/0.0005
    assert np.all(abs(richardson) <= 2*uncertainty)


def test_association_column_and_charged_refusal() -> None:
    from tests.equilibrium.test_cross_association_declarations import document as associated
    from tests.native_inputs import held
    from tests.packets import PUBLIC_ARCHIVE

    def mixture(step: float) -> Mixture:
        d = associated(rule=True)
        d["topology"]["edges"][0]["energy_over_k"]["value"]["magnitude"] += step
        h = Parameters.from_mapping(d).eos_fingerprint
        d["transport"] = [row(h, [i], "molecular_cubic", A=0., B=-0.5, C=0.05, D=-0.01)
                          for i in ("ethanol", "water")]
        return Mixture(Parameters.from_mapping(d), active_parameters=[ActiveParameter(F.AssociationEnergyOverK, [1, 4])])

    direction = Density(0., 0., [0., 0.], [Delta(F.AssociationEnergyOverK, [1, 4], 1.)])
    exact = mixture(0.).density_actions(351., 10000., x=[0.5, 0.5], observables=[O.Viscosity],
                                       directions=[direction]).results[0]

    def value(step: float) -> float:
        v = mixture(step).state(351., rho=10000., x=[0.5, 0.5]).viscosity
        assert v is not None
        return v

    diff = [(value(h)-value(-h))/(2*h) for h in (0.4, 0.2, 0.1)]
    assert abs(diff[2]-diff[1]) < abs(diff[1]-diff[0])
    assert exact.value is not None
    same(exact.action, (4*diff[2]-diff[1])/3, exact.value / 351.)
    if not PUBLIC_ARCHIVE:
        result = held().pressure_actions(298.15, 1e5, phase="liquid", x=[0.98, 0.01, 0.01],
                                         observables=[O.Viscosity, O.Pressure], directions=[]).results
        assert result[0].status == Status.UnsupportedTransport
        assert result[0].value is None and "unsupported" in (result[0].diagnostic or "")
        assert result[1].value is not None


def test_projected_transport_and_generic_properties() -> None:
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
    from pyomo.environ import ConcreteModel, value  # type: ignore[import-untyped]

    from epcsaft.idaes import property_configuration
    from epcsaft.idaes._saturation import project_model

    model = Mixture(Parameters.from_mapping(declared()), active_parameters=[
        ActiveParameter(F.Viscosity, [4]), ActiveParameter(F.SelfDiffusion, [0])])
    second, indices = project_model(model, ("c1",))
    assert indices == (0,) and second.active_parameter_values == [0.2]
    first, indices = project_model(model, ("c0",))
    assert indices == (1,) and first.active_parameter_values == [-0.45]
    m = ConcreteModel()
    m.props = GenericParameterBlock(**property_configuration(
        first, phases=("vapor",), temperature_ref=300., pressure_ref=1e5,
        state_bounds={"flow_mol": (0., 2., 10.), "temperature": (250., 300., 450.), "pressure": (5e4, 1e5, 1e6)}))
    m.states = m.props.build_state_block([0], defined_state=True)
    state = m.states[0]
    state.temperature.set_value(300.)
    state.pressure.set_value(1e5)
    state.mole_frac_phase_comp["vapor", "c0"].set_value(1.)
    direct = first.state(300., P=1e5, phase="vapor")
    same(value(state.visc_d_phase["vapor"]), direct.viscosity, 1e-5)
    same(value(state.therm_cond_phase["vapor"]), direct.thermal_conductivity, 0.1)
    same(value(state.diffus_phase_comp["vapor", "c0"]), direct.self_diffusion, 1e-5)


def test_self_diffusion_repeated_parameter() -> None:
    model = Pure(Parameters.from_mapping(declared(), components=["c0"]),
                    active_parameters=[ActiveParameter(F.SelfDiffusion, [0])])
    delta = Delta(F.SelfDiffusion, [0], 1.)
    for k in (1, 2, 3):
        density = model.density_actions(300., 40., observables=[O.SelfDiffusion],
                                        directions=[Density(0., 0., [0.], [delta])]*k).results[0]
        pressure = model.pressure_actions(300., 1e5, phase="vapor", observables=[O.SelfDiffusion],
                                          directions=[Pressure(0., 0., [0.], [delta])]*k).results[0]
        for result in (density, pressure):
            same(result.action, result.value, result.value)


@pytest.mark.release
def test_local_reference_replay(evidence: Any) -> None:
    """Explicit, rights-compatible schema-1 inputs only. No coefficient tables or downloads.

    FeOs a508463, pcsaft/parameters.rs propane_parameters and nonane_heptane_parameters.
    Hopp et al., DOI 10.1021/acs.iecr.8b02406, CO2 SI fluid and self-diffusion rows.
    The two pressure calculations use the same transport expressions. The
    dispersion tables have different published precision, so retain both native
    FeOs and FeOs re-evaluated with the Engine dispersion constants.
    """
    import os
    from pathlib import Path

    root = os.environ.get("EPCSAFT_TRANSPORT_REFERENCES")
    if not root:
        pytest.skip("external property declarations not supplied")
    for name, t, p, phase, x, observable, published, matched in (
        ("propane", 300., 1e5, "vapor", [1.], O.Viscosity, 7.968577939136966e-6, 7.968577939135355e-6),
        ("propane", 300., 1e5, "vapor", [1.], O.SelfDiffusion, 4.618446012839263e-6, 4.61844601284054e-6),
        ("propane", 300., 5e6, "liquid", [1.], O.ThermalConductivity, 0.10235004278657887, 0.10235004276996289),
        ("nonane-heptane", 303.15, 5e7, "liquid", [0.25, 0.75], O.Viscosity, 0.0006829832864678726, 0.0006829832859409193),
        ("co2", 300., 1e5, "vapor", [1.], O.SelfDiffusion, None, 1.8088663009972384e-5),
    ):
        model = (Pure if len(x) == 1 else Mixture)(Parameters.from_json(Path(root) / f"{name}.json"))
        result = model.pressure_actions(t, p, phase=phase, x=x, observables=[observable], directions=[])
        actual = result.results[0].value
        evidence.observe(f"{name}-{observable}", temperature=t, pressure=p, density=result.molar_density,
                         original=published, matched=matched, actual=actual)
        same(actual, matched, matched)


def test_transport_domain_and_reference() -> None:
    d = declared()
    d["domains"] = [dict(domain_id="visc", kind="fit-range", temperature_min=250.,
                         temperature_max=310., temperature_unit="kelvin")]
    d["transport"][2]["domain"] = "visc"
    m = Mixture(Parameters.from_mapping(d))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.state(320., rho=1000., x=[0.5, 0.5])
    for t in (310., 320.):
        visc, cond = m.density_actions(t, 1000., x=[0.5, 0.5], directions=[],
                                       observables=[O.Viscosity, O.ThermalConductivity]).results
        assert visc.status == Status.Available and visc.value is not None
        assert visc.diagnostic == ("temperature outside transport domain" if t > 310. else None)
        assert cond.diagnostic is None
    d = document([(1., 3., 0., 20.)])
    h = Parameters.from_mapping(d).eos_fingerprint
    d["transport"] = [row(h, ["c0"], "molecular_cubic", A=0., B=0., C=0., D=0.)]
    pure = Pure(Parameters.from_mapping(d))
    result, = pure.density_actions(300., 100., directions=[], observables=[O.Viscosity]).results
    assert result.status == Status.InvalidTransportReference and result.value is None


def test_equilibrium_embeds_transport_document() -> None:
    from tests.equilibrium.test_asl_equilibrium_record import G0, THETA0, TP0, fgh, record
    from tests.native_inputs import water_isobutanol

    base = water_isobutanol()
    d = dict(document_mapping(base.parameters))
    h = Parameters.from_mapping(d).eos_fingerprint
    d["transport"] = [row(h, [name], "molecular_cubic", A=0., B=-0.5, C=0.05, D=-0.01)
                      for name in base.component_ids]
    model = Mixture(Parameters.from_mapping(d, components=base.component_ids), active_parameters=_core.model_active_parameters(base._model))
    q = [*TP0, *G0, *THETA0]
    assert fgh(record(model), q, 0, 0)[0] == fgh(record(base), q, 0, 0)[0]
    assert model.state(293.15, P=1e5, phase="liquid", x=G0).viscosity


def test_eos_fit_with_transport(evidence: Any) -> None:
    from epcsaft import regression
    from tests.native_inputs import budget

    truth = document()
    truth["components"][0]["coefficients"][2]["value"]["magnitude"] = 205.
    truth["pairs"][0]["coefficients"][0]["value"]["magnitude"] = -0.02
    model = Mixture(Parameters.from_mapping(truth))
    observations = []
    for x in (0.1, 0.25, 0.4, 0.55):
        rho = model.state(350., P=2e5, phase="vapor", x=[x, 1-x]).molar_density
        observations.append(regression.density(model.parameters, 350., 2e5, {"c0": x, "c1": 1-x},
                                                phase="vapor", observed=rho, form="log_ratio", mass_basis=False))
    fits = []
    for d in (document(), declared()):
        p = Parameters.from_mapping(d)
        coordinates = [
            regression.coordinate(p, [("dispersion_energy_over_k", "c0", 1)], origin=200., scale=10., bounds=(180., 220.)),
            regression.coordinate(p, [("k_ij", ("c0", "c1"), 1)], origin=0., scale=0.1, bounds=(-0.2, 0.2)),
        ]
        fit = regression.fit(p, coordinates, observations, controls=budget())
        assert fit.status == "converged" and fit.usable and fit.trial_failures == 0
        assert fit.physical == pytest.approx([205., -0.02])
        fits.append((fit.physical, fit.final_cost))
    assert fits[0] == fits[1]
    evidence.observe("transport-refit", physical=fit.physical, cost=fit.final_cost, refused=fit.trial_failures)
    fitted = regression.fitted_parameters(p, fit)
    saved: Any = document_mapping(fitted)
    assert Parameters.from_mapping(saved).eos_fingerprint == fitted.eos_fingerprint != p.eos_fingerprint
    assert all(r["origin_eos_fingerprint"] == p.eos_fingerprint for r in saved["transport"])
    saved["transport"][0]["eos_fingerprint"] = p.eos_fingerprint
    with pytest.raises(ParameterError, match="stale EOS fingerprint"):
        Parameters.from_mapping(saved)


def test_sequential_transport_refits_preserve_first_origin() -> None:
    from epcsaft import regression
    from tests.native_inputs import budget

    p = Parameters.from_mapping(declared())
    origin = p.eos_fingerprint
    hashes = {origin}
    truth = document()
    for i, start, target in ((0, 200., 205.), (1, 150., 155.), (0, 205., 210.)):
        truth["components"][i]["coefficients"][2]["value"]["magnitude"] = target
        model = Mixture(Parameters.from_mapping(truth))
        rho = model.state(350., P=2e5, phase="vapor", x=[0.5, 0.5]).molar_density
        obs = regression.density(model.parameters, 350., 2e5, {"c0": 0.5, "c1": 0.5},
                                 phase="vapor", observed=rho, form="log_ratio", mass_basis=False)
        coord = regression.coordinate(p, [("dispersion_energy_over_k", f"c{i}", 1)],
                                      origin=start, scale=10., bounds=(start-20., start+20.))
        fit = regression.fit(p, [coord], [obs], controls=budget())
        assert fit.usable and fit.physical == pytest.approx([target])
        p = regression.fitted_parameters(p, fit)
        saved = document_mapping(p)
        current = p.eos_fingerprint
        assert current not in hashes
        hashes.add(current)
        assert Parameters.from_mapping(saved).eos_fingerprint == current
        assert isinstance(saved["transport"], list)
        assert {r["origin_eos_fingerprint"] for r in saved["transport"]} == {origin}
        assert {r["eos_fingerprint"] for r in saved["transport"]} == {current}
        assert "epcsaft.asl.property.v6" in property_asl_record(Mixture(p))
