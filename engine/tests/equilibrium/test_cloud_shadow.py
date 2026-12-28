"""Synthetic discrete homologues and one neutral junction, following the native cloud fixtures."""
import math
import sys
from typing import Any

import pytest

from epcsaft import DomainWarning, Mixture, ParameterError, Parameters, _core, equilibrium as eq
from tests.equilibrium.test_open_specs import electrolyte
from tests.equilibrium.test_phase_diagrams_critical import REL, packet, phase


def homologues(*chains: float, mass: float | None = .02, bounded: bool = False) -> Mixture:
    components, pairs = [], []
    for i, m in enumerate((1., *chains)):
        fixed: dict[str, Any] = {"charge_number": {"value": dict(magnitude=0, unit="elementary-charge")}}
        if mass is not None:
            fixed["molar_mass"] = {"value": dict(magnitude=mass * m, unit="kg / mol")}
        fields = [("segment_count", m, "dimensionless"), ("segment_diameter", 3.6, "angstrom"),
                  ("dispersion_energy_over_k", 200., "kelvin")]
        components.append(dict(component_id=f"s{i}", fixed=fixed, coefficients=[
            dict(identity=f"component/s{i}/{key}", family=key, value=dict(magnitude=v, unit=unit))
            for key, v, unit in fields]))
        for j in range(i):
            pairs.append(dict(component_id_a=f"s{j}", component_id_b=f"s{i}", coefficients=[
                dict(identity=f"pair/s{j}/s{i}/k_ij", family="k_ij",
                     value=dict(magnitude=.08 if j == 0 else 0., unit="dimensionless"))]))
    domains = [dict(domain_id="cloud-test", kind="fit-range", temperature_max=400., temperature_unit="kelvin")]
    return Mixture(Parameters.from_mapping(dict(domains=domains if bounded else [], schema="epcsaft.parameters", schema_version=1, components=components,
        pairs=pairs, model_families=[dict(kind="base", choice="pc-saft"), dict(kind="association", choice="none"),
                                    dict(kind="electrolyte", choice="none"), dict(kind="permittivity", choice="none")])))


def seed(model: Mixture, xi: float = .24, t: float = 423., p: float = 5e7, eta: tuple[float, float] = (.21, .29),
         beta: float = .08, weights: tuple[float, ...] = (1.,), shadow: list[float] | None = None) -> eq.CloudSeed:
    masses = model.parameters.molar_masses
    n = [(1. - xi) / masses[0], *(xi * w / m for w, m in zip(weights, masses[1:], strict=True))]
    x = [v / sum(n) for v in n]
    if shadow is None:
        y = [v * math.exp(beta * m / .02) for v, m in zip(x[1:], masses[1:], strict=True)]
        shadow = [1. - sum(y), *y]
    phases = [eq.PhaseSeed("liquid", z, e / model._model.packing_fraction_coefficient(t, z))
              for z, e in zip((x, shadow), eta, strict=True)]
    return eq.CloudSeed(xi, eq.DiagramSeed(t, p, phases))


def options(lo: float = .185, hi: float = .56, step: float = .2, minimum: float = .02) -> eq.CloudOptions:
    o = eq.CloudOptions(xi=(lo, hi), max_branches=5)
    o.arc.temperature_bounds = (50., 800.)
    o.arc.initial_step = o.arc.maximum_step = step
    o.arc.minimum_step = minimum
    o.arc.resolution = 1e-6
    o.arc.max_steps = 80
    return o


def binary(model: Mixture, s: eq.CloudSeed, o: eq.CloudOptions) -> eq.CloudCurve:
    return eq.cloud_shadow_curve(model, solvent={"s0": 1.}, polymer={"s1": 1.}, T=423., seeds=[s], options=o)


def moments(point: eq.PolymerPhase, x: list[float], masses: tuple[float, ...]) -> None:
    w = [v * m for v, m in zip(x, masses, strict=True)]
    total = sum(w[1:])
    mn = total / sum(x[1:])
    mw = sum(v * m for v, m in zip(w[1:], masses[1:], strict=True)) / total
    assert point.polymer_mass_fractions == pytest.approx([v / total for v in w[1:]], rel=REL)
    assert (point.xi, point.mn, point.mw, point.dispersity) == pytest.approx(
        (total / sum(w), mn, mw, mw / mn), rel=REL)


def test_binary_passage_and_flash() -> None:
    model = homologues(16.)
    for s in (seed(model), seed(model, .55, 423., 4.5e7, (.28, .22), -.08)):
        curve = binary(model, s, options())
        assert all(not a.thresholds for a in curve.arms)
        passage, = curve.critical
        assert passage.critical.success and passage.far is not None and passage.to is not None
        assert passage.xi == pytest.approx(.387644489600, rel=REL)
        before, after = curve.arms[passage.from_arm], curve.arms[passage.to]
        assert (before.points[-1].feed.xi - passage.xi) * (after.points[0].feed.xi - passage.xi) < 0.
        assert len(after.points) > 1
        assert passage.critical.pressure is not None
        assert passage.critical.pressure == pytest.approx(50143798.530239, rel=REL)
        for near, far in [(before.points[-1], before.points[-2]), (after.points[0], after.points[1])]:
            assert abs(near.pressure - passage.critical.pressure) < abs(far.pressure - passage.critical.pressure)
        first = before.points[0]
        state = before.states[0]
        x, y = state.mole_fractions[:2], state.mole_fractions[2:]
        flash = eq.solve_equilibrium(model, eq.Problem(T=423., P=first.pressure,
            feed=eq.Amounts(dict(zip(model.component_ids, [(a + b) / 2 for a, b in zip(x, y, strict=True)], strict=True))),
            phases=[eq.Phase(f"L{i}", kind="liquid", composition_guess=[z[0] + 1e-5, z[1] - 1e-5])
                    for i, z in enumerate((x, y))]))
        assert flash.success, flash.message
        assert flash.mole_fractions == pytest.approx(state.mole_fractions, rel=REL)
        assert flash.molar_densities == pytest.approx(state.molar_densities, rel=REL)
        moments(first.feed, flash.mole_fractions[:2], model.parameters.molar_masses)
        moments(first.shadow, flash.mole_fractions[2:], model.parameters.molar_masses)


def test_intersection_with_unitful_sequence() -> None:
    quantity = pytest.importorskip("pint").get_application_registry().Quantity
    model = homologues(16.)
    s, o = seed(model), options()
    point = binary(model, s, o).arms[0].points[0]
    s.state.pressure = quantity(point.pressure / 1e5, "bar")
    s.state.temperature = quantity(423., "K")
    s.xi = quantity(24., "percent")
    o.xi = (quantity(18.5, "percent"), quantity(56., "percent"))
    mapped = eq.cloud_shadow_curve(model, solvent=[1., 0.], polymer=[0., 1.], T=s.state.temperature, seeds=[s], options=o)
    assert mapped.arms[0].points[0].pressure == pytest.approx(point.pressure, rel=REL)
    cross = eq.cloud_shadow_curve(model, solvent=[1., 0.], polymer=[0., 1.], P=s.state.pressure, seeds=[s], options=o)
    passage, = cross.critical
    assert passage.to is not None and not any(a.thresholds for a in cross.arms)
    assert passage.critical.temperature == pytest.approx(438.0534817922, rel=REL)
    q = cross.arms[0].points[0]
    assert (q.temperature, q.feed.xi, q.shadow.xi) == pytest.approx((423., point.feed.xi, point.shadow.xi), rel=REL)


def test_threshold_and_fractionation() -> None:
    model = homologues(16., 32., 64.)
    weights = (.3, .4, .3)
    s = seed(model, t=505., eta=(.16, .25), beta=.025, weights=weights)
    curve = eq.cloud_shadow_curve(model, solvent={"s0": 1.}, polymer=[0., *weights], T=505.,
                                  seeds=[s], options=options(.12, .56, .25, .001))
    passage = curve.critical[0]
    assert passage.to is not None
    arm = curve.arms[passage.from_arm]
    turn, = arm.thresholds
    records = {"auxiliary": arm.trace.auxiliary, "accepted": arm.states}

    def fraction(ref: eq.PathRecord) -> float:
        r = records[ref.kind][ref.index]
        assert abs(r.mole_fractions[3] - r.mole_fractions[7]) > REL
        w = [x * m for x, m in zip(r.mole_fractions[:4], model.parameters.molar_masses, strict=True)]
        return sum(w[1:]) / sum(w)

    xi = fraction(turn.best)
    assert xi == pytest.approx(.294527738901, rel=REL)
    assert abs(xi - passage.xi) > max(abs(fraction(side) - xi) for side in turn.sides)
    for a in curve.arms:
        for point, state in zip(a.points, a.states, strict=True):
            x, y = state.mole_fractions[:4], state.mole_fractions[4:]
            assert point.feed.polymer_mass_fractions == pytest.approx(weights, rel=REL)
            moments(point.shadow, y, model.parameters.molar_masses)
            u, v, z = [math.log(y[i] / x[i]) for i in range(1, 4)]
            assert z == pytest.approx(v + 2 * (v - u), rel=REL, abs=1e-12)


def test_lean_bound_keeps_prefix() -> None:
    model = homologues(16., 32., 3880.)
    weights = (.5, .49, .01)
    s = seed(model, .75, 450., 31032264., (.279, .133), weights=weights,
             shadow=[1. - .00484706 - .00013577, .00484706, .00013577, sys.float_info.min])
    curve = eq.cloud_shadow_curve(model, solvent={"s0": 1.}, polymer=[0., *weights], T=450.,
                                  seeds=[s], options=options(.5, .95, .3, .001))
    a = curve.arms[0]
    lean = a.lean
    assert lean is not None and (lean.phase, lean.species) == (1, 3)
    assert lean.required < lean.bound == math.log(sys.float_info.min) and lean.residual > 0.
    assert lean.ln_x - lean.residual == pytest.approx(lean.required, rel=REL)
    assert len(a.points) == len(a.states) > 1
    assert a.points[-1].shadow.polymer_mass_fractions[2] > 0.


def test_monitor_and_junction_domains() -> None:
    model = packet()
    # MassLever.moments for x_water=.64 in the native packet fixture (log-sum-exp rounding).
    xi = .6982803840245669
    s = eq.CloudSeed(xi, eq.DiagramSeed(364.2, 98200., [phase("liquid", .64, 23000.), phase("vapor", .73, 33.)]))
    o = options(xi - .015, xi, .1, .001)

    def trace() -> eq.CloudCurve:
        with pytest.warns(DomainWarning, match="temperature"):
            return eq.cloud_shadow_curve(model, solvent={"water": 1.}, polymer={"isobutanol": 1.},
                                         T=364.2, seeds=[s], options=o)

    off = trace()
    assert not off.junctions and all(not a.trace.monitor.scans for a in off.arms)
    assert not any(e.trials for a in off.arms for e in a.trace.attempt_log)
    o.monitor = eq.MonitorOptions(searches=100, trials=5000)
    on = trace()
    j = on.junctions[0]
    assert j.success and j.pressure == pytest.approx(98214.13716, rel=REL)
    assert off.arms[1].states[-1].mole_fractions[0] > j.mole_fractions[0] >= on.arms[1].states[-1].mole_fractions[0]
    assert on.arms[1].trace.event_status == eq.EventStatus.Located
    assert any(a.incident == 0 and len(a.points) > 1 for a in on.arms)
    assert on.domain_violations and not on.critical
    offset = sum(len(a.trace.domain_violations or []) for a in on.arms)
    assert [(d.phase, d.variable) for d in on.domain_violations[offset:]] == [
        (i, v) for i in range(3) for v in ("temperature", "pressure")]


def test_domain_rows_include_critical_and_reflected_correctors_once() -> None:
    model = homologues(16., bounded=True)
    with pytest.warns(DomainWarning, match="temperature"):
        curve = binary(model, seed(model), options())
    assert curve.domain_violations
    offset = sum(len(a.trace.domain_violations or []) for a in curve.arms)
    extra = curve.domain_violations[offset:]
    assert [d.phase for d in extra] == [0, 0, 1]
    assert extra[0].row + 1 == extra[1].row == extra[2].row


def test_shared_budget_keeps_unresolved_passage() -> None:
    model = homologues(16.)
    s, o = seed(model), options()
    full = binary(model, s, o)
    n = full.arms[0].trace.work.attempts
    for cap in (2, n + 1, n + 2):
        o.work_limits = eq.EquilibriumWorkLimits(attempts=cap)
        curve = binary(model, s, o)
        assert curve.exhausted and curve.work.attempts == cap
        assert curve.arms[0].points == full.arms[0].points[:min(cap, len(full.arms[0].points))]
        if cap > n:
            passage, = curve.critical
            assert passage.to is None and (passage.far is not None) == (cap == n + 2)


@pytest.mark.parametrize(("control", "value"), [
    ("straddle", True), ("monitor", eq.MonitorOptions()), ("event_policy", eq.EventPolicy.Stop),
    ("initial_axis", "pressure"), ("sign", -1.), ("parameterization", "natural"), ("max_branches", 1),
    ("max_subsets", 0), ("envelope_max_log_step", .2), ("work_limits", eq.EquilibriumWorkLimits(attempts=1)),
    ("direction", -1.), ("target", ("temperature", 400.)),
])
def test_unsupported_arc_controls(control: str, value: Any) -> None:
    model = homologues(16.)
    s, o = seed(model), options()
    if control in ("target", "direction"):
        # These are absent on the slotted continuation declaration.
        class ExtendedArc(eq.Continuation):
            pass
        o.arc = ExtendedArc()
        o.arc.straddle = False
        o.arc.parameterization = "arclength"
        o.arc.envelope_max_log_step = .05
    setattr(o.arc, control, value)
    with pytest.raises(ParameterError, match=control):
        binary(model, s, o)
    with pytest.raises(ParameterError, match=control):
        _core.cloud_shadow_curve(model._model, [1., 0.], [0., 1.], 423., None, [s], o)


def test_invalid_levers_and_models() -> None:
    model = homologues(16., 32.)
    for solvent, polymer in [([1., 0., 0.], [0., 1., 0.]), ([.5, .5, 0.], [0., .5, .5]),
                             ([1., 0., 0.], [0., -.1, 1.1]), ([1., 0., 0.], [0., .4, .4])]:
        with pytest.raises(ParameterError, match="disjoint"):
            eq.cloud_shadow_curve(model, solvent=solvent, polymer=polymer, T=423., seeds=[])
    with pytest.raises(ParameterError, match="unknown species"):
        eq.cloud_shadow_curve(model, solvent={"unknown": 1.}, polymer={"s0": 1.}, T=423., seeds=[])
    with pytest.raises(ParameterError, match="neutral"):
        eq.cloud_shadow_curve(electrolyte(), solvent=[1., 0., 0., 0.], polymer=[0., .3, .3, .4], T=423., seeds=[])
    for mass in (None, 0., -.02):
        with pytest.raises(ParameterError, match="mass"):
            eq.cloud_shadow_curve(homologues(16., mass=mass), solvent=[1., 0.], polymer=[0., 1.], T=423., seeds=[])


def test_invalid_sections_and_seeds_keep_preflight_curve() -> None:
    model = homologues(16.)
    for t, p in [(None, None), (423., 5e7)]:
        with pytest.raises(ParameterError, match="one positive"):
            eq.cloud_shadow_curve(model, solvent=[1., 0.], polymer=[0., 1.], T=t, P=p, seeds=[])
    s, o = seed(model), options()
    with pytest.raises(ParameterError, match="invalid cloud"):
        eq.cloud_shadow_curve(model, solvent=[1., 0.], polymer=[0., 1.], T=423., seeds=[])
    o.monitor = eq.MonitorOptions(phases=[eq.Phase("L", kind="liquid")])
    with pytest.raises(ParameterError, match="both liquid and vapor"):
        binary(model, s, o)
    for xi, match in [(.1, "interior"), (.3, "off-lever")]:
        s.xi = xi
        with pytest.raises(ParameterError, match=match) as exc:
            binary(model, s, options())
        curve: eq.CloudCurve = getattr(exc.value, "curve")
        assert curve.work.attempts == 0 and not curve.arms
