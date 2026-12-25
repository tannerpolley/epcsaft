"""Fixed-feed property diagrams on the Gross methane and ethane packet."""
import json
import math
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R, CaloricBasis, DensityBranch, DomainWarning, EosError, IdealCorrelation, IdealInterval,
    IdealPolynomial, Mixture, ParameterError, Parameters, Pure, ThermochemistryRecord, _core, equilibrium as eq,
)
from tests.eos.test_neutral_properties import basic_ideal, neutral_model
from tests.eos.test_state import _MEA_ORDER
from tests.equilibrium import test_mirabilite_thenardite as sulfate
from tests.equilibrium.test_continuation import mixture
from tests.equilibrium.test_neutral_coexistence import CASES, SOLVED, package_rows
from tests.native_inputs import mea_mapping
from tests.packets import parameters_json

L, V = eq.PhaseKind.Liquid, eq.PhaseKind.Vapor
VOL, H, S = eq.PropertyQuantity.MolarVolume, eq.PropertyQuantity.Enthalpy, eq.PropertyQuantity.Entropy
Z = {"methane": .5, "ethane": .5}
REL = 1e-10


def methane(record: ThermochemistryRecord | None = None) -> Pure:
    params = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",))
    return Pure(params, thermochemistry=record or basic_ideal(1))


def complete(curve: eq.PropertyCurve) -> list[eq.PropertyPoint]:
    assert curve.status == eq.LineStatus.Complete, curve.failure
    assert curve.points and curve.point_failures == [None] * len(curve.points)
    assert all(p is not None for p in curve.points)
    return [p for p in curve.points if p is not None]


@pytest.mark.parametrize("pure", [True, False])
def test_homogeneous_rows(pure: bool) -> None:
    model = methane() if pure else neutral_model("methane_ethane")
    x = [1.] if pure else [.5, .5]
    rows = [
        eq.Homogeneous(temperature=[180., 180.], pressure=[1e5, 2e5], branch=DensityBranch.Vapor),
        eq.Homogeneous(temperature=[150., 160.], pressure=[2e6], branch=DensityBranch.Liquid),
        eq.Homogeneous(temperature=[180., -1., 210.], molar_density=[100.]),
    ]
    diagram = eq.property_diagram(model, feed=x, T=150., isolines=rows)
    for line, curve, phase in zip(rows, diagram.lines, ["vapor", "liquid", None], strict=True):
        batch = model.states(line.temperature, P=line.pressure, rho=line.molar_density, phase=phase, x=x)
        assert len(curve.points) == len(curve.point_failures) == len(line.temperature)
        for i, point in enumerate(curve.points):
            if line.temperature[i] < 0.:
                assert curve.status == eq.LineStatus.Partial and point is None
                assert batch.cause[i] and batch.cause[i] in str(curve.point_failures[i])
                continue
            assert point is not None and curve.point_failures[i] is None
            pressure = line.pressure[i % len(line.pressure)] if line.pressure else None
            state = model.state(line.temperature[i], P=pressure, rho=100. if phase is None else None, phase=phase, x=x)
            assert point.phases[0].state.molar_density == batch.molar_density[i] == state.molar_density
            assert point.bulk(H) == state.total_enthalpy and point.bulk(S) == state.total_entropy
            assert point.bulk(VOL) == state.molar_volume


def test_pure_endpoints_saturation_levers_and_clapeyron() -> None:
    model = methane()
    d = eq.property_diagram(model, T=150., isolines=[eq.Saturation(T=160.), eq.Saturation(T=200.), eq.Quality(.35)])
    points = complete(d.dome)
    assert d.dome.path.stop == eq.ContinuationStop.critical_endpoint
    critical = d.dome.critical
    assert critical is not None and d.dome.critical_failure is None
    assert abs(critical.temperature - 191.40058128833417) < 1e-9
    assert all(p.temperature < critical.temperature for p in points)
    assert complete(d.lines[0])[0].temperature == pytest.approx(160., rel=REL)
    assert d.lines[1].status == eq.LineStatus.Refused and "critical" in str(d.lines[1].failure)
    for p in points[:3]:
        sat = _core.pure_saturation_pressure(model._model, p.temperature, 1)
        assert sat.available and sat.first_derivative is not None
        assert p.pressure == pytest.approx(sat.pressure_pa, rel=REL)
        liquid, vapor = p.phase(L).state, p.phase(V).state
        assert liquid.molar_density == pytest.approx(sat.liquid_density_mol_per_m3, rel=REL)
        assert vapor.molar_density == pytest.approx(sat.vapor_density_mol_per_m3, rel=REL)
        ds = (vapor.molar_volume - liquid.molar_volume) * sat.first_derivative
        assert vapor.total_entropy is not None and liquid.total_entropy is not None
        assert vapor.total_enthalpy is not None and liquid.total_enthalpy is not None
        assert vapor.total_entropy - liquid.total_entropy == pytest.approx(ds, rel=REL)
        assert vapor.total_enthalpy - liquid.total_enthalpy == pytest.approx(p.temperature * ds, rel=REL)
    q = complete(d.lines[2])[0]
    assert q.vapor_mole_fraction() == .35 and q.feed_phase is None
    levers = [eq.Lever(k, q.bulk(k)) for k in (VOL, H, S)]
    back = eq.property_diagram(model, P=q.pressure, isolines=[*levers, eq.Lever(VOL, 1.), eq.Saturation(P=q.pressure)])
    assert complete(back.dome)[0].temperature == pytest.approx(150., rel=REL)
    assert complete(back.lines[-1])[0].temperature == pytest.approx(150., rel=REL)
    assert back.lines[-2].status == eq.LineStatus.Refused
    for line, curve in zip(levers, back.lines[:3], strict=True):
        for node in complete(curve):
            assert node.bulk(line.quantity) == pytest.approx(line.value, rel=REL, abs=1e-12)
    tv = eq.flash(model, feed=eq.Amounts({"methane": 1.}), T=q.temperature, P=eq.Free(q.pressure),
                  volume_m3=q.bulk(VOL))
    assert tv.success and eq.property_point(tv).vapor_mole_fraction() == pytest.approx(.35, rel=REL)


def test_mixture_switch_and_truncation() -> None:
    model = neutral_model("methane_ethane")
    d = eq.property_diagram(model, feed=Z, P=1e5, guess=120.)
    points = complete(d.dome)
    path = d.dome.path
    assert path.stop == eq.ContinuationStop.reached_target
    assert len(path.critical_points) == 1 and len(path.turns) == 2
    assert len(points) == len(path.states)
    for p in points:
        assert p.feed_phase is not None
        assert p.phases[p.feed_phase].composition == pytest.approx([.5, .5], rel=REL)
    for i, kind in [(0, L), (-1, V)]:
        p = eq.property_point(path.states[i])
        assert p.feed_phase is not None and p.phases[p.feed_phase].kind == kind
        assert p.bulk(H) == pytest.approx(p.phase(kind).state.total_enthalpy, rel=REL)
        assert p.bulk(S) == pytest.approx(points[i].bulk(S), rel=REL)
    options = eq.PropertyDiagramOptions()
    options.arc.pressure_bounds = (1e4, 5e6)
    cut = eq.property_diagram(model, feed=eq.MoleFractions(Z), P=1e5, guess=120., options=options).dome
    assert cut.status == eq.LineStatus.Partial and cut.path.stop == eq.ContinuationStop.left_domain
    assert 0 < len(cut.points) == len(cut.path.states) < len(points)


def test_quality_clapeyron_ph_mass_and_readback() -> None:
    model = neutral_model("methane_ethane")
    rows = package_rows(CASES / "2001-gross/results", "neutral-ph")
    ref = {(r["phase"], r["quantity"], r["component"]): float(r["value"]) for r in rows if r["use"] == "gate"}
    beta = ref["vapor", "beta_vapor", ""]
    options = eq.PropertyDiagramOptions(target=("pressure", 1e6))
    options.arc.initial_axis, options.arc.sign = "pressure", -1.
    d = eq.property_diagram(model, feed=Z, P=1.2e6, guess=180., options=options, isolines=[eq.Quality(beta)])
    curve = d.lines[0]
    points = complete(curve)
    assert curve.path.stop == eq.ContinuationStop.reached_target and len(points) == len(curve.path.states) > 1
    p = points[-1]
    assert p.temperature == pytest.approx(float(rows[0]["temperature_K"]), rel=SOLVED)
    assert p.pressure == pytest.approx(float(rows[0]["pressure_Pa"]), rel=SOLVED)
    assert p.bulk(H) == pytest.approx(float(rows[0]["target"]), rel=SOLVED)
    assert p.vapor_mole_fraction() == pytest.approx(beta, rel=SOLVED)
    for kind, label in [(L, "liquid"), (V, "vapor")]:
        f = p.phase(kind)
        assert f.state.molar_density == pytest.approx(ref[label, "rho", ""], rel=SOLVED)
        assert f.composition == pytest.approx([ref[label, "x", str(i)] for i in range(2)], rel=SOLVED)
    mass = (.016043 + .03007) / 2
    assert p.molar_mass() == pytest.approx(mass, rel=REL)
    vapor_mass = p.phase(V).state.molar_mass
    assert vapor_mass is not None
    assert p.vapor_mass_fraction() == pytest.approx(beta * vapor_mass / mass, rel=REL)
    assert abs(p.vapor_mass_fraction() - beta) > 1e-3
    for k in (VOL, H, S):
        assert p.bulk(k, mass=True) * mass == pytest.approx(p.bulk(k), rel=REL)
    for k, target in [(H, "enthalpy_j"), (S, "entropy_j_per_k")]:
        assert p.bulk(k, basis=CaloricBasis.Declared) == p.bulk(k)
        with pytest.raises(EosError, match="missing formation reference"):
            p.bulk(k, basis=CaloricBasis.Formation)
        spec: dict[str, Any] = {target: p.bulk(k)}
        flash = eq.flash(model, feed=eq.Amounts(Z), T=eq.Free(180.), P=p.pressure, **spec)
        assert flash.success
        other = eq.property_point(flash)
        assert other.temperature == pytest.approx(p.temperature, rel=REL)
        assert other.vapor_mole_fraction() == pytest.approx(beta, rel=REL)
        assert other.bulk(k) == pytest.approx(p.bulk(k), rel=REL)


def test_missing_mass_readback() -> None:
    # Neutral parameter documents require masses. Ion masses are optional,
    # so exercise standalone readback on a declared, electroneutral liquid.
    doc = mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 4))
    for component in doc["components"]:
        if component["component_id"] in _MEA_ORDER[3:]:
            component["fixed"].pop("molar_mass", None)
    model = Mixture(Parameters.from_mapping(doc, components=_MEA_ORDER), thermochemistry=basic_ideal(9))
    x = (.80, .10, .05, .02, .02, .005, 0., .005, 0.)
    feed = eq.Amounts(dict(zip(_MEA_ORDER, x, strict=True)))
    result = eq.solve_equilibrium(model, eq.Problem(T=313.15, P=1e5, feed=feed, phases=[eq.Phase("L", kind="liquid")]))
    assert result.success
    p = eq.property_point(result)
    assert p.bulk(H) == pytest.approx(model.state(313.15, P=1e5, x=x, phase="liquid").total_enthalpy, rel=REL)
    for read in (p.molar_mass, p.vapor_mass_fraction, lambda: p.bulk(H, mass=True)):
        with pytest.raises(EosError, match="molar mass"):
            read()


def test_thermal_range() -> None:
    anchor = 170.
    law = IdealPolynomial([2.5 * R], anchor, 2.5 * R * anchor,
                          R * (2.5 + 2.5 * math.log(anchor) + math.log(R / 1e5)))
    record = ThermochemistryRecord(1e5, [[IdealInterval(100., anchor, True, True, IdealCorrelation(law, 1e5))]])
    d = eq.property_diagram(methane(record), T=150., isolines=[eq.Lever(H, 0.)])
    p = complete(d.dome)[-1]
    assert p.temperature > anchor and p.pressure > 0. and p.bulk(VOL) > 0.
    assert p.phase(L).composition == [1.]
    for k in (H, S):
        with pytest.raises(EosError, match="species 0"):
            p.bulk(k)
    assert d.lines[0].status == eq.LineStatus.Partial and d.lines[0].points
    assert all(node is not None and node.temperature <= anchor for node in d.lines[0].points)


def test_property_point_refuses_solids() -> None:
    result = eq.solve_equilibrium(sulfate.mixture(), sulfate.sulfate_problem(298.15, 3.))
    assert result.success and result.solid_amounts[0] > 0.
    with pytest.raises(EosError, match="fluid-only.*mirabilite"):
        eq.property_point(result)


@pytest.mark.parametrize(("control", "value"), [
    ("monitor", eq.MonitorOptions()), ("event_policy", eq.EventPolicy.Stop),
    ("temperature_bounds", (120., 180.)), ("pressure_bounds", (1e4, 5e6)),
])
def test_unsupported_controls(control: str, value: Any) -> None:
    model = methane()
    options = eq.PropertyDiagramOptions()
    setattr(options.arc, control, value)
    with pytest.raises(ParameterError, match=control):
        eq.property_diagram(model, T=150., options=options)
    with pytest.raises(ParameterError, match=control):
        _core.property_diagram(model._model, [1.], 150., None, None, [], options)


def test_preflight() -> None:
    model = neutral_model("methane_ethane")
    for t, p in [(None, None), (150., 1e5)]:
        with pytest.raises(ParameterError, match="exactly one"):
            eq.property_diagram(model, feed=Z, T=t, P=p)
    with pytest.raises(ParameterError, match="feed"):
        eq.property_diagram(model, T=150.)
    with pytest.raises(EosError, match="species 0.*thermal") as exc:
        eq.property_diagram(mixture(), feed=Z, T=150.)
    assert "species 0 = methane" in exc.value.__notes__[0]
    work = getattr(exc.value, "diagram").work
    assert work.attempts == work.iterations == work.evaluations == work.hessian_calls == 0
    for line in (eq.Saturation(T=180.), eq.Lever(H, 0.)):
        with pytest.raises(EosError, match="continue_equilibrium.*trace_segments"):
            eq.property_diagram(model, feed=Z, T=150., isolines=[line])
    for beta in (0., 1.):
        with pytest.raises(ParameterError, match="quality"):
            eq.property_diagram(model, feed=Z, T=150., isolines=[eq.Quality(beta)])
    with pytest.raises(ParameterError, match="width"):
        eq.property_diagram(model, feed=Z, T=150., isolines=[eq.Homogeneous(temperature=[150.], pressure=[1., 2.])])
    discovery = eq.StabilityOptions()
    discovery.mode = _core.DiscoveryMode.Fast
    with pytest.raises(ParameterError, match="Full"):
        eq.property_diagram(model, feed=Z, T=150., options=eq.PropertyDiagramOptions(discovery=discovery))


def test_shared_limits_preserve_prefix() -> None:
    model = methane()
    full = eq.property_diagram(model, T=150.).dome
    points = complete(full)
    for limit, value, cause in [("attempts", full.work.attempts - 1, eq.WorkLimit.attempts),
                                ("iterations", full.work.iterations // 2, eq.WorkLimit.iterations),
                                ("seconds", 0., eq.WorkLimit.deadline)]:
        limits = eq.EquilibriumWorkLimits()
        setattr(limits, limit, value)
        d = eq.property_diagram(model, T=150., options=eq.PropertyDiagramOptions(work_limits=limits),
                                isolines=[eq.Quality(.4), eq.Saturation(T=165.)])
        assert d.dome.exhausted == cause and d.dome.failure
        assert len(d.dome.points) == len(d.dome.path.states) <= len(points)
        if limit == "attempts":
            assert d.dome.points and d.dome.critical is None
        for p, reference in zip(d.dome.points, points):
            assert p is not None
            assert (p.temperature, p.pressure, p.bulk(H)) == (reference.temperature, reference.pressure, reference.bulk(H))
        assert all(line.status == eq.LineStatus.NotStarted for line in d.lines)


def bounded_methane(maximum: float) -> Pure:
    doc = json.loads(parameters_json("gross-2001-methane-ethane", 3).read_text())
    doc["domains"] = [{"domain_id": "property-test", "kind": "fit-range",
                       "temperature_max": maximum, "temperature_unit": "kelvin"}]
    return Pure(Parameters.from_mapping(doc, components=("methane",)), thermochemistry=basic_ideal(1))


def test_derived_lines_reuse_dome_domains() -> None:
    model = bounded_methane(145.)
    with pytest.warns(DomainWarning):
        dome_only = eq.property_diagram(model, T=150.)
    with pytest.warns(DomainWarning):
        d = eq.property_diagram(model, T=150., isolines=[eq.Quality(.4), eq.Lever(H, -1000.)])
    assert dome_only.domain_violations and d.domain_violations
    assert d.dome.domain_violations and d.dome.path.domain_violations
    assert len(d.domain_violations) == len(dome_only.domain_violations) == len(d.dome.domain_violations)
    assert [v.row for v in d.dome.domain_violations] == [v.row for v in d.dome.path.domain_violations]
    for line in d.lines:
        assert complete(line) and line.domain_violations is None


def test_failed_batch_domain_rows() -> None:
    batch = eq.Homogeneous(temperature=[210., -1., 220.], molar_density=[100.])
    with pytest.warns(DomainWarning):
        d = eq.property_diagram(bounded_methane(195.), T=150., isolines=[eq.Quality(.4), batch])
    line = d.lines[1]
    assert line.points[1] is None and line.point_failures[1]
    assert line.domain_violations and d.domain_violations
    assert [v.row for v in line.domain_violations] == [0, 2]
    path = d.dome.path
    offset = len(path.states) + len(path.critical_points) + len(path.auxiliary) + len(path.rejected)
    assert [v.row for v in d.domain_violations] == [offset, offset + 2]


def test_units_and_domain_rows() -> None:
    quantity = pytest.importorskip("pint").get_application_registry().Quantity
    model = bounded_methane(195.)
    line = eq.Homogeneous(temperature=[quantity(-63.15, "degC")], molar_density=[quantity(.1, "mol/liter")])
    with pytest.warns(DomainWarning):
        d = eq.property_diagram(model, T=quantity(-123.15, "degC"), guess=quantity(10., "bar"),
                                isolines=[line, eq.Lever(H, quantity(-1., "kJ/mol"))])
    assert complete(d.dome)[0].temperature == pytest.approx(150., rel=REL)
    assert complete(d.lines[0])[0].phases[0].state.molar_density == pytest.approx(100., rel=REL)
    assert complete(d.lines[1])[0].bulk(H) == pytest.approx(-1000., rel=REL)
    assert d.domain_violations and len(d.domain_violations) == 1
    assert d.domain_violations[0].value == pytest.approx(210., rel=REL)
