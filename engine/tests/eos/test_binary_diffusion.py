"""Binary kinetic correlations on the native density and pressure charts.

Schmitt, Hasse & Stephan (2025), doi:10.1038/s41467-025-57780-z, CC BY 4.0.
SI Table 2 coefficients transcribed in tracer, solvent order. Source Data
Figs. 5a and 7a,b expressed here in 10^-9 m²/s and mole fraction of species 2.
Fig. 5a B53:F53 and B78:F78 are at 308 and 298 K. Column I gives the
experimental temperatures. Supplementary Software example_hexane+dodecane.jl
uses different fits from SI Table 2 and 86.175 g/mol instead of 86.18.
The independent Julia comparison is EntropyScaling.jl@107f9b88 test_framework.jl.
"""
import math
from typing import Any

import numpy as np
import pytest

from epcsaft import (
    ActiveParameter, DensityActionDirection as Density, GAS_CONSTANT_J_PER_MOL_K as R,
    Mixture, ParameterFamily as F, Parameters, PressureActionDirection as Pressure,
    PropertyActionStatus as Status, PropertyObservable as O, Pure, StatePoint, _core,
)
from epcsaft.eos import ParameterActionDirection as Delta, property_asl_record
from epcsaft.equilibrium import critical_point
from epcsaft.parameters import parameter_document
from tests.eos.test_transport import document, row, same
from tests.packets import PACKETS

LIGHT = (3.0576, 3.7983, 236.77, 86.18)
HEAVY = (5.306, 3.8959, 249.21, 170.34)
AROMATIC = (2.8149, 3.7169, 285.69, 92.14)
FRAMEWORK = [(-2.5414, -1.9186), (-4.6610, -3.2021), (-4.0610, -3.4267), (-2.5463, -1.8070)]
ALKANES = [(-2.5414, -1.9186), (-4.3257, -3.2885), (0., -5.3751), (0., -3.1396)]
TRACERS = [(-4.0978, -1.0285), (-2.6050, -1.5678)]
OBS = [O.SelfDiffusion, O.MaxwellStefanDiffusion]


def inputs(fits: list[tuple[float, float]] = FRAMEWORK, *, species: list[tuple[float, float, float, float]] | None = None,
           step: float = 0.) -> dict[str, Any]:
    d = document(species or ([AROMATIC, LIGHT] if fits == TRACERS else [LIGHT, HEAVY]))
    for i, j, scale in ((0, 0, 0.23), (1, 1, 0.14), (0, 2, 21.)):
        d["components"][i]["coefficients"][j]["value"]["magnitude"] += step*scale
    d["pairs"][0]["coefficients"][0]["value"]["magnitude"] = step*0.045
    h = Parameters.from_mapping(d).eos_fingerprint
    records = []
    for ids, (a, b) in zip([["c0"], ["c1"], ["c0", "c1"], ["c1", "c0"]][-len(fits):], fits, strict=True):
        if ids == ["c0", "c1"]:
            a += step*0.31
            b -= step*0.27
        records.append(row(h, ids, "binary_entropy", alpha2=a, alpha3=b))
    records.append(row(h, ["c0", "c1"], "binary_entropy", xi=1.+step*0.08))
    for r in records:
        r.update(source_id="EntropyScaling.jl@107f9b88" if fits == FRAMEWORK else "10.1038/s41467-025-57780-z",
                 locator="test_framework.jl" if fits == FRAMEWORK else "SI Table 2")
    d["transport"] = records
    return d


def test_framework_and_critical(evidence: Any) -> None:
    d = inputs()
    model = Mixture(Parameters.from_mapping(d))
    for x, obs, expected in ((0.25, OBS[0], [1.746913, 1.097029]), (0.6, OBS[1], [1.912959])):
        composition = [x, 1.-x]
        batch = model.pressure_actions(298.15, 1e5, x=composition, phase="liquid", observables=[obs], directions=[])
        assert batch.molar_density is not None
        density = model.density_actions(298.15, batch.molar_density, x=composition, observables=[obs], directions=[])
        for r, q, ref in zip(batch.results, density.results, expected, strict=True):
            assert r.value and r.form == "binary_entropy" and r.unit == "m^2/s", r.diagnostic
            evidence.observe(f"framework-{x}-{r.component}", external=ref, calculated=r.value*1e9,
                             density=batch.molar_density, references=r.diffusion_references)
            same(r.value, q.value, ref*1e-9)
            assert abs(r.value*1e9/ref-1.) <= 1e-5
        if obs == OBS[1]:
            gamma = model.thermodynamic_factor(298.15, 1e5, x=composition, phase="liquid", amount_mol=1., dependent="c1")
            factor, mutual = gamma.gamma[0][0], batch.results[0].value
            assert factor is not None and mutual is not None
            fick = factor*mutual
            evidence.observe("fick", external=1.967921, calculated=fick*1e9)
            assert abs(fick*1e9/1.967921-1.) <= 1e-5
    for i, record in enumerate(batch.results[0].diffusion_references):
        pure = Pure(Parameters.from_mapping(d, components=[f"c{i}"]))
        check = critical_point(pure, T_guess=[500., 650.][i], P_guess=2e6, rho_guess=[2800., 1500.][i])
        assert check.success, check.message
        at = [record["critical_"+name] for name in ("temperature", "pressure", "density")]
        reference = [check.temperature, check.pressure, check.molar_densities[0]]
        evidence.observe(f"critical-{i}", calculated=at, reference=reference)
        assert np.max(abs(np.array(at)/reference-1)) <= 1e-12
        assert max(map(abs, record["critical_residual"])) <= 1e-12
        assert min(map(abs, record["critical_pivots"])) > 1e-12
        b = pure.virial_coefficient_actions(298.15, temperature_direction=298.15)
        same(record["dilute_entropy"], b.second+b.second_action, b.second_action)


@pytest.mark.parametrize("t,p,x2,expected", [
    (308.15, 1e5, 0.5050505050505051, [2.58549538, 1.65193511]),
    (298.15, 1e5, 0.5050505050505051, [2.22907599, 1.42803682]),
    (308.15, 1e5, 0.2525252525252525, [3.36936550, 2.20511738]),
    (298.15, 1e5, 0.2525252525252525, [2.94741590, 1.93453336]),
    (340., 1e5, 0.494949494949495, [5.06316449]),
    (385., 1e5, 0.494949494949495, [4262.31428]),
    (540., 4e6, 0.494949494949495, [29.7149738]),
    (547.18, 4e6, 0.494949494949495, [33.8112374]),
    (590., 4e6, 0.494949494949495, [158.319918]),
])
def test_source_data(t: float, p: float, x2: float, expected: list[float], evidence: Any) -> None:
    pair = len(expected) == 1
    model = Mixture(Parameters.from_mapping(inputs(TRACERS if pair else ALKANES)))
    phase = "vapor" if t in (385., 590.) else "liquid"
    result = model.pressure_actions(t, p, phase=phase, x=[1.-x2, x2], observables=OBS, directions=[])
    if pair:
        assert all(r.status == Status.MissingTransport for r in result.results[:2])
    rows = result.results[2:] if pair else result.results[:2]
    for r, target in zip(rows, expected, strict=True):
        assert r.value, r.diagnostic
        evidence.observe(f"source-{r.component}", external=target, calculated=r.value*1e9, rho=result.molar_density,
                         temperature=t, pressure=p, x2=x2, source="Table 2")
        if pair:
            assert abs(r.value*1e9/target-1.) <= 1e-5
    if t == 340.:
        pure = Pure(Parameters.from_mapping(inputs(TRACERS), components=["c0"]))
        check = critical_point(pure, T_guess=600., P_guess=4e6, rho_guess=3100.)
        assert check.success, check.message
        record = rows[0].diffusion_references[0]
        calculated = [record["critical_"+name] for name in ("temperature", "pressure", "density")]
        reference = [check.temperature, check.pressure, check.molar_densities[0]]
        evidence.observe("critical-aromatic", calculated=calculated, reference=reference)
        assert np.max(abs(np.array(calculated)/reference-1)) <= 1e-12
    if not pair:
        # Isolate the temperature, coefficient and mass changes. Do not
        # attribute the model columns to the inconsistent Table 2 inputs.
        def replay(fits: list[tuple[float, float]], mass: float) -> Any:
            doc = inputs(fits, species=[(LIGHT[0], LIGHT[1], LIGHT[2], mass), HEAVY])
            m = Mixture(Parameters.from_mapping(doc))
            replayed = m.pressure_actions(t-0.15, p, phase=phase, x=[1.-x2, x2], observables=[OBS[0]], directions=[])
            return np.array([r.value for r in replayed.results])*1e9

        at_model_t = replay(ALKANES, 86.18)
        software = replay(FRAMEWORK, 86.18)
        workbook = replay(FRAMEWORK, 86.175)
        evidence.observe("basis", table_at_model_t=at_model_t.tolist(), software_at_rounded_mass=software.tolist(),
                         software_at_example_mass=workbook.tolist())
        assert np.all(abs(at_model_t/expected-1.) > 1e-5)
        assert np.all(abs(workbook/expected-1.) <= 1e-5)


@pytest.mark.parametrize("name,t,rho", [
    ("hydrogen peroxide", 740., 12000.), ("2,3-butanediol", 630., 3200.),
    ("1,5-diaminopentane", 620., 2200.), ("3-ethyloxy-propylamine", 570., 2700.),
    ("1,5-pentanediol", 680., 2700.), ("3-amino-1-propanol", 600., 3400.),
    ("2-butyl-2-ethyl-1,3-propanediol", 720., 1600.), ("3-chloro-1,2-propanediol", 715., 3400.),
    ("p-nitrophenol", 830., 2800.), ("chlorosulfuric acid", 610., 5100.),
])
def test_associating_critical(name: str, t: float, rho: float, evidence: Any) -> None:
    packet = "feos-esper-2023/1"
    if not (PACKETS / packet / "packet.toml").is_file():
        pytest.skip("Esper packet is not restored")
    d: dict[str, Any] = dict(parameter_document(PACKETS, ((packet, (name, "hexane")),), k_ij={(name, "hexane"): 0.}))
    h = Parameters.from_mapping(d).eos_fingerprint
    ids = [name, "hexane"]
    d["transport"] = [row(h, pair, "binary_entropy", alpha2=-2., alpha3=-2.) for pair in (ids, ids[::-1])]
    d["transport"].append(row(h, ids, "binary_entropy", xi=1.))
    model = Mixture(Parameters.from_mapping(d))
    result = model.density_actions(350., 100., x=[0.5, 0.5], observables=[OBS[1]], directions=[]).results[0]
    assert result.status == Status.Available, result.diagnostic
    record = result.diffusion_references[0]
    pure = Pure(Parameters.from_packets(PACKETS, [(packet, [name])]))
    check = critical_point(pure, T_guess=t, P_guess=5e6, rho_guess=rho)
    assert check.success, check.message
    at = [record["critical_"+key] for key in ("temperature", "pressure", "density")]
    reference = [check.temperature, check.pressure, check.molar_densities[0]]
    evidence.observe(name, calculated=at, reference=reference)
    assert np.max(abs(np.array(at)/reference-1)) <= 1e-12


@pytest.mark.parametrize("fits,i", [(TRACERS, 0), (FRAMEWORK, 2), (FRAMEWORK, 0)])
def test_pure_fit_precedence(fits: list[tuple[float, float]], i: int) -> None:
    d = inputs(fits, species=[LIGHT, HEAVY, AROMATIC] if i == 2 else None)
    fit = row(d["transport"][0]["eos_fingerprint"], [f"c{i}"], "self_cubic", a=0.1, b=0.2, c=0.01)
    x = [float(j == i) for j in range(len(d["components"]))]

    def evaluate(rows: list[dict[str, Any]]) -> Any:
        model = Mixture(Parameters.from_mapping(dict(d, transport=rows)))
        return model.density_actions(330., 1800., x=x, observables=[OBS[0]], directions=[]).results[i]

    baseline = evaluate([fit])
    mixed = evaluate([*d["transport"], fit])
    assert mixed.form == "self_cubic" and mixed.value == baseline.value and mixed.value > 0.
    assert mixed.energy_order == 1 and not mixed.diffusion_references


def test_symmetry_limits_and_support() -> None:
    d = inputs()
    m = Mixture(Parameters.from_mapping(d))
    reverse = Mixture(Parameters.from_mapping(d, components=["c1", "c0"]))
    dup = Mixture(Parameters.from_mapping(inputs([(-2., -1.)]*4, species=[LIGHT]*2)))

    def values(model: Mixture, x: float) -> list[float]:
        r = model.density_actions(330., 1800., x=[x, 1.-x], observables=OBS, directions=[]).results
        assert [(q.component, q.pair) for q in r] == [(0, None), (1, None), (None, (0, 1))]
        assert all(q.value for q in r)
        return [q.value for q in r if q.value is not None]

    for x in (0., 0.37, 1.):
        a, b, pair = values(m, x)
        rb, ra, rp = values(reverse, 1.-x)
        for left, right in ((a, ra), (b, rb), (pair, rp)):
            same(left, right, left)
        if x != 0.37:
            same(a if x == 0. else b, pair, pair)
        u, v, w = values(dup, x)
        same(u, v, u)
        same(v, w, v)
    point = StatePoint(m, temperature=330., density=1800., fraction=[0.37, 0.63])
    a, b, pair = values(m, 0.37)
    assert point.diffusion("c0") == a and point.state.diffusion("c1") == b
    assert point.diffusion("c1", "c0") == pair
    three = Mixture(Parameters.from_mapping(inputs(species=[LIGHT, HEAVY, AROMATIC])))
    rows = three.density_actions(330., 1800., x=[0.2, 0.3, 0.5], observables=OBS, directions=[]).results
    assert len(rows) == 6 and all(r.status == Status.UnsupportedTransport for r in rows)


def test_dilute_switch(evidence: Any) -> None:
    model = Mixture(Parameters.from_mapping(inputs()))
    t, x, rho = 350., [0.3, 0.7], 1e-13
    q = model.density_actions(t, rho, x=x, observables=[OBS[1]], directions=[]).results[0]
    assert q.value
    a, b = q.diffusion_references
    avogadro = 6.02214076e23
    energy = math.sqrt(a["critical_temperature"]*b["critical_temperature"])/1.321
    diameter = sum((0.129*R/avogadro*r["critical_temperature"]/1.321/r["critical_pressure"])**(1/3)
                   for r in (a, b))/2
    # Independent evaluation of the zero-density expression. Each solvent
    # contributes its own local minimum even when the gas switch is nearly one.
    z = t/energy
    omega = -1.1036729 + sum(u/z**k + v*math.log(z)**k for k, (u, v) in enumerate(zip(
        [2.6431984, 0.0060432255, -0.15158773, 0.054237938, -0.0090468682, 0.00061742007],
        [1.6690746, -0.69145890, 0.15502132, -0.020642189, 0.0015402077, -0.000049729535], strict=True), 1))
    kinetic = 3*math.sqrt(R*t*(1/0.08618+1/0.17034)/(2*math.pi))/(8*avogadro*diameter**2*omega)
    virial = model.virial_coefficient_actions(t, x, temperature_direction=t)
    c = 3*((virial.second+virial.second_action)/avogadro)**(2/3)/(8*math.sqrt(math.pi)*diameter**2*omega)
    w = 1/(1+math.exp(-10))
    expected = kinetic/(w+(1-w)*c*(x[0]/a["minimum"]+x[1]/b["minimum"]))
    evidence.observe("dilute", calculated=rho*q.value, limit=expected, kinetic=kinetic)
    same(rho*q.value, expected, kinetic)
    assert abs(expected/kinetic-1) > 1e-7


COORDINATES = [(F.SegmentCount, [0], 0.23), (F.SigmaConstant, [1], 0.14), (F.DispersionEnergyOverK, [0], 21.),
               (F.Kij, [1, 2], 0.045), (F.BinaryDiffusion, [4], 0.31), (F.BinaryDiffusion, [5], -0.27),
               (F.BinaryCorrection, [0], 0.08)]


@pytest.mark.parametrize("pressure", [False, True])
def test_resolved_actions(pressure: bool, evidence: Any) -> None:
    active = [ActiveParameter(f, ix) for f, ix, _ in COORDINATES]
    delta = [Delta(f, ix, v) for f, ix, v in COORDINATES]
    axis = Pressure if pressure else Density
    # Liquid pressure actions stress the limiting minima. A dilute gas
    # density chart exposes the actual mixture virial and its cross action.
    rate = 2e5 if pressure else 20.
    direction = axis(12., rate, [0.04, -0.04], delta)
    other = axis(-6., -rate/2, [0.02, -0.02], delta[:3])

    def evaluate(step: float, directions: list[Any]) -> Any:
        m = Mixture(Parameters.from_mapping(inputs(step=step)), active_parameters=active)
        t, x = (360. if pressure else 650.)+12.*step, [0.35+0.04*step, 0.65-0.04*step]
        if pressure:
            batch = m.pressure_actions(t, 2e6+step*rate, phase="liquid", x=x, observables=OBS, directions=directions)
        else:
            batch = m.density_actions(t, 420.+step*rate, x=x, observables=OBS, directions=directions)
        assert all(r.status == Status.Available for r in batch.results)
        assert all(r.energy_order == (5 if len(directions) >= 2 else 4) for r in batch.results)
        return np.array([r.action if directions else r.value for r in batch.results])

    value = evaluate(0., [])
    for k, lower in enumerate(([], [direction], [other, direction]), 1):
        exact = evaluate(0., [*lower, direction])
        reverse = evaluate(0., [direction, *lower])
        estimates = [(evaluate(h, lower)-evaluate(-h, lower))/(2*h) for h in (0.04, 0.02, 0.01)]
        coarse, middle, fine = estimates
        extrapolated = (64*fine-20*middle+coarse)/45
        evidence.observe(f"order-{k}", exact=exact.tolist(), centered=[v.tolist() for v in estimates],
                         relative=abs(extrapolated/exact-1).tolist())
        assert np.all(abs(fine-middle) < abs(middle-coarse))
        for a, b, c, natural in zip(exact, reverse, extrapolated, value, strict=True):
            same(a, b, natural)
            same(a, c, natural)
            assert abs(c/a-1.) <= 1e-10


@pytest.mark.parametrize("key", ["self_diffusion:0", "self_diffusion:1", "maxwell_stefan_diffusion:0:1"])
def test_binary_callback(key: str, evidence: Any) -> None:
    from tests.eos.test_asl_property_record import property_fgh
    from epcsaft.equilibrium import NeutralReference, ReactionLogPolynomial, ReactionReference, ReferenceSourceBasis, Solid

    active = [ActiveParameter(f, ix) for f, ix, _ in COORDINATES]
    model = Mixture(Parameters.from_mapping(inputs()), active_parameters=active)
    solid = Solid("test", formula={"c1": 1.}, correlation=ReactionLogPolynomial(
        0., 50., 0., 0., 300., 200., 400., "analytic-source"),
        reference=ReactionReference(ReferenceSourceBasis.CommonMolalityInfiniteDilution, 1e5),
        molar_volume_m3_per_mol=1e-5)
    ref = NeutralReference(solvent="c0", standard_molality_mol_per_kg=1., solute_molality_ratios={"c1": 1.})
    wire = property_asl_record(model, solids=[solid._native(model)], neutral_reference=ref._native(model))
    rows = _core.property_asl_rows(model._model, 1)
    assert "epcsaft.asl.property.v6" in wire and rows["joule_thomson_coefficient"] == 12
    selector = rows[key]
    assert selector in (13, 14, 15)
    assert rows["bulk_relative_permittivity"] == 16
    q = np.array([360., 2e6, 0.7, 1.3, *model.active_parameter_values])
    v, g, hessian = property_fgh(wire, q, selector, 2)
    state = model.state(360., P=2e6, x=[0.35, 0.65], phase="liquid")
    ids = [model.component_ids[int(i)] for i in key.split(":")[1:]]
    same(v, state.diffusion(*ids), v)
    scale = np.array([360., 2e6, 1., 1., 1., 1., 100., 0.1, 1., 1., 1.])
    errors = []
    for step in (0.002, 0.001, 0.0005):
        columns = []
        for dq in np.diag(scale*step):
            plus = property_fgh(wire, q+dq, selector, 1)
            minus = property_fgh(wire, q-dq, selector, 1)
            columns.append((np.r_[plus[0], plus[1]]-np.r_[minus[0], minus[1]])/(2*step))
        errors.append((np.array(columns).T-np.vstack((g, hessian))*scale)*np.r_[1., scale][:, None]/v)
    richardson = (4*errors[2]-errors[1])/3
    evidence.observe("normalized", gradient=float(np.max(abs(richardson[0]))),
                     hessian=float(np.max(abs(richardson[1:]))))
    assert np.max(abs(errors[2])) < np.max(abs(errors[1])) < np.max(abs(errors[0]))
    uncertainty = abs((4*errors[1]-errors[0])/3-richardson)/15 + 64*np.finfo(float).eps/0.0005
    assert np.all(abs(richardson) <= 2*uncertainty)


def test_phase_diffusion_selectors() -> None:
    from idaes.models.properties.modular_properties.base.generic_property import GenericParameterBlock  # type: ignore[import-untyped]
    from pyomo.environ import ConcreteModel, value  # type: ignore[import-untyped]
    from epcsaft.idaes import PressureProperties, property_configuration

    model = Mixture(Parameters.from_mapping(inputs()))
    block = ConcreteModel()
    block.props = GenericParameterBlock(**property_configuration(
        model, phases=("liquid",), temperature_ref=360., pressure_ref=2e6,
        state_bounds={"flow_mol": (0., 2., 10.), "temperature": (250., 360., 450.), "pressure": (5e4, 2e6, 5e6)}))
    block.states = block.props.build_state_block([0], defined_state=True)
    state = block.states[0]
    state.temperature.set_value(360.)
    state.pressure.set_value(2e6)
    for i, x in zip(model.component_ids, [0.35, 0.65], strict=True):
        state.mole_frac_phase_comp["liquid", i].set_value(x)
    direct = model.state(360., P=2e6, phase="liquid", x=[0.35, 0.65])
    for i in model.component_ids:
        same(value(state.diffus_phase_comp["liquid", i]), direct.diffusion(i), 1e-9)
    pair = PressureProperties.maxwell_stefan_diffusion(state, "liquid", "c1", "c0")
    same(value(pair), direct.diffusion("c0", "c1"), 1e-9)


def test_projected_site_pair_action() -> None:
    """The second solvent's two reciprocal site slots become [1, 2] in its projection."""
    from tests.equilibrium.test_cross_association_declarations import document as associated

    def evaluate(step: float, directions: list[Density]) -> Any:
        d = associated(rule=True)
        d["topology"]["edges"][1]["energy_over_k"]["value"]["magnitude"] += step
        h = Parameters.from_mapping(d).eos_fingerprint
        d["transport"] = [row(h, ids, "binary_entropy", alpha2=-2., alpha3=-2.)
                          for ids in (["ethanol", "water"], ["water", "ethanol"])]
        d["transport"].append(row(h, ["ethanol", "water"], "binary_entropy", xi=1.))
        model = Mixture(Parameters.from_mapping(d), active_parameters=[ActiveParameter(F.AssociationEnergyOverK, [11, 14])])
        return model.density_actions(351., 10000., x=[0.5, 0.5], observables=[OBS[1]], directions=directions).results[0]

    delta = Delta(F.AssociationEnergyOverK, [11, 14], 1.)
    exact = evaluate(0., [Density(0., 0., [0., 0.], [delta])])
    coarse, middle, fine = [(evaluate(h, []).value-evaluate(-h, []).value)/(2*h) for h in (4., 2., 1.)]
    assert abs(fine-middle) < abs(middle-coarse)
    same(exact.action, (64*fine-20*middle+coarse)/45, exact.value/2500.7)
