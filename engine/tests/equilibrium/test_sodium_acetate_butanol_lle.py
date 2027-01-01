"""Reacting acetate tie lines and their nonreacting water/1-butanol/sodium acetate control."""
import csv
import json
import math
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, Parameters, _core, equilibrium as eq
from epcsaft.parameters import parameter_document
from tests.equilibrium.test_prescribed_liquid_composition import F, ROW, STATE, value
from tests.packets import PACKETS, PUBLIC_ARCHIVE

pytestmark = pytest.mark.skipif(PUBLIC_ARCHIVE, reason="Held inputs are excluded from the public source archive")

CASE = "sodium-acetate-butanol-reacting-lle"
ANALYSIS = Path(__file__).resolve().parents[1] / "cases" / CASE
PACKET = f"{CASE}/1"
SPECIES = ("water", "1-butanol", "sodium-cation", "acetate-anion", "acetic-acid", "hydrogen-cation", "hydroxide-anion")
CHARGE = (0, 0, 1, -1, 0, 1, -1)
T, P, LN10, M_W = 298.15, 1.0e5, math.log(10.0), 0.01801528
MASS = {"water": 18.01528, "1-butanol": 74.1216, "salt": 82.03379}


def solve_tie_line_one() -> tuple[Mixture, dict[str, Any], dict[str, float], Any]:
    mix = Mixture(Parameters.from_mapping(parameter_document(PACKETS, [(PACKET, SPECIES)])))
    reactions = json.loads((PACKETS / PACKET / "parameters" / "reactions.json").read_text(encoding="utf-8"))["reactions"]
    with (ANALYSIS / "inputs" / "source" / "table-s1-ch3coona.csv").open() as stream:
        row = next(csv.DictReader(line for line in stream if not line.startswith("#")))
    n = [(float(row[f"aq_{c}"]) + float(row[f"org_{c}"])) / 2 / MASS[c] for c in ("water", "1-butanol", "salt")]
    total = sum(n) + n[2]
    feed = dict(zip(SPECIES, (n[0] / total, n[1] / total, n[2] / total, n[2] / total, 0.0, 0.0, 0.0)))
    s = feed["sodium-cation"]
    aq, org = [0.9, 0.01, 1.5 * s, 1.5 * s, 1e-7, 1e-12, 1e-6], [0.3, 0.6, s / 10, s / 10, 1e-7, 1e-12, 1e-8]
    aq[0], org[1] = 1 - sum(aq[1:]), 1 - org[0] - sum(org[2:])
    problem = eq.Problem(
        T=T, P=P, feed=eq.Amounts(feed), row_tolerance=1e-10,
        reactions=[eq.Reaction(r["stoichiometry"], name=name,
                               reference=eq.ReactionReference(eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution),
                               correlation=eq.ReactionLogPolynomial(-r["pK"] * LN10, 0, 0, 0, T, T, T, f"molality-pK-{name}"))
                   for name, r in reactions.items()],
        neutral_reference=eq.NeutralReference(solvent="water", standard_molality_mol_per_kg=1.0,
                                              solute_molality_ratios={c: 1 for c in SPECIES[1:]}),
        phases=[eq.Phase("aqueous", kind="liquid", support=SPECIES, amount=eq.Free(), composition_guess=aq),
                eq.Phase("organic", kind="liquid", support=SPECIES, amount=eq.Free(), composition_guess=org)])
    return mix, reactions, feed, eq.solve_equilibrium(mix, problem)


def test_tie_line_one_conserves_closes_and_holds_acetate_in_both_liquids() -> None:
    """Falsifies wrong reaction stoichiometry or constants, a lost organic charge split, and drift in the pinned point."""
    mix, reactions, feed, r = solve_tie_line_one()
    assert r.success and r.requested_tolerance_met and r.convergence.residual <= 1e-10
    x = [list(r.mole_fractions[:7]), list(r.mole_fractions[7:])]
    n = list(r.amounts)
    state = [mix.state(T, rho=r.molar_densities[p], x=x[p]) for p in range(2)]

    def total(f: Callable[[list[float]], float]) -> float:
        return math.fsum(n[p] * f(x[p]) for p in range(2))
    assert abs(total(lambda v: v[2]) - feed["sodium-cation"]) <= 1e-12
    assert abs(total(lambda v: v[3] + v[4]) - feed["acetate-anion"]) <= 1e-12
    assert abs(total(lambda v: v[1]) - feed["1-butanol"]) <= 1e-12
    assert abs(total(lambda v: v[0] + v[6]) - feed["water"]) <= 1e-12
    assert abs(total(lambda v: v[5] + v[4] - v[6])) <= 1e-12  # proton condition
    for p in range(2):
        assert abs(sum(c * xi for c, xi in zip(CHARGE, x[p]))) / sum(abs(c) * xi for c, xi in zip(CHARGE, x[p])) <= 1e-12
        assert abs(state[p].pressure / P - 1) <= 1e-8
    lna = []
    for p in range(2):
        density, potential = state[p].molar_density, state[p].residual_chemical_potential_over_rt
        assert density is not None and potential is not None
        residual = cast(list[float], potential)
        lna.append([math.log(x[p][i] * density) + residual[i] for i in range(7)])
    d = [lna[1][i] - lna[0][i] for i in range(7)]
    for name, rx in reactions.items():
        nu = rx["stoichiometry"]
        contraction = r.neutral_reference_diagnostics[list(reactions).index(name)].terminal_contraction
        assert contraction is not None
        target = -rx["pK"] * LN10 + (sum(nu.values()) - nu.get("water", 0)) * math.log(M_W) + contraction
        for p in range(2):
            assert abs(math.fsum(q * lna[p][SPECIES.index(c)] for c, q in nu.items()) - target) <= 1e-10
    assert all(abs(d[i]) <= 1e-10 for i in (0, 1, 4))  # neutral phase transfer
    assert abs(d[2] + d[3]) <= 1e-10  # Na+ Ac- mean-ionic transfer
    assert abs(d[5] - d[2]) <= 1e-10 and abs(d[6] - d[3]) <= 1e-10  # shared electric offset
    assert min(x[1][2], x[1][3]) >= 1e-6  # acetate is substantial in the organic liquid
    assert math.isclose(x[1][2], 5.270184253091113e-4, rel_tol=1e-6)  # pinned organic x(Na+), tie line 1


def _acetate_case() -> Any:
    import importlib.util

    spec = importlib.util.spec_from_file_location("acetate_declaration", ANALYSIS / "scripts" / "run.py")
    assert spec is not None and spec.loader is not None
    run = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run)
    return run


def test_hmf_row_four_without_hmf_acetic_acid_association_meets_row_tolerance() -> None:
    """Table S3 row 4 with HMF/HAc cross association off, feed shares 0.5 and 0.7 (#1094).

    The proton moiety H+ + HAc - OH- sits at the 1e-6 trace size, so a polish trial that crosses it rescaled its row
    by 1e6 and every contracting step read as growth; the solve stalled at 5e-8.
    """
    run = _acetate_case()
    case = run.CASES["hmf"]
    mix = run.mixture(case, hmf_cross_off=("acetic-acid",))
    for share in (0.5, 0.7):
        r = run.solve(case, run.P.SPECIES["hmf"], mix, 3, share=share)["result"]
        assert r.success and r.requested_tolerance_met and r.convergence.residual <= 1e-10, (share, r.message)


def _prescribed(t: float, x: list[float], guess: list[float]) -> eq.Problem:
    return eq.Problem(T=t, P=eq.Free(P), row_tolerance=ROW,
                      prescribed_liquid_composition=dict(zip(SPECIES[:4], x, strict=True)),
                      phases=[eq.Phase("aqueous", kind="liquid"),
                              eq.Phase("organic", kind="liquid", composition_guess=guess)])


@dataclass
class _Pair:
    state: eq.EquilibriumResult
    errors: eq.EquilibriumNumericalEstimates
    volts: float
    allowance: float


def _pair(model: Mixture, c: _core.CompiledSystem, r: eq.EquilibriumResult, key: str, evidence: Any,
          failures: list[str], *, path: bool = False, prescribed_errors: tuple[float, ...] = ()) -> _Pair | None:
    """Re-evaluate the two liquids and estimate the original state on its fixed-control chart."""
    if not path:
        evidence.observe(key, **r.to_dict())
    if not (r.success and r.requested_tolerance_met and r.phase_count == 2):
        failures.append(key + "/solve")
        return None
    t, p = value(r.temperature), value(r.pressure)
    y = list(r.coordinates)
    if path:
        del y[c.primal_size]  # T alone, before the conserved and electric multipliers
    e = c.numerical_estimates(y, t, p, [] if path else r.amounts, r.mole_fractions,
                             r.molar_densities, r.packing_fractions, prescribed_errors)
    fields = [e.pressure, *e.composition, *e.densities]
    evidence.observe(key + "/estimates", delta_K=t-T, delta_Pa=p-P, prescribed_errors=prescribed_errors,
                     cause=e.cause, rank=e.rank, condition=e.condition, residuals=e.residuals, floors=e.row_floor,
                     radii=[(v.absolute, v.chart, v.resolved, v.cause) for v in fields])
    if e.cause or not all(v.resolved and math.isfinite(v.absolute) for v in fields) or e.pressure.absolute > 1000:
        failures.append(key + "/unresolved")
        return None
    x = [r.phase_mole_fractions(i) for i in range(2)]
    distance = math.dist(*x)
    if not (distance > .01 and x[0][0] > x[1][0] and x[0][2] > x[1][2]
            and all(abs(sum(z)-1) <= STATE and abs(z[2]-z[3]) <= STATE for z in x)):
        failures.append(key + "/identity-or-charge")
    liquids = [model.state(t, rho=d, x=z, derived_properties=True) for d, z in zip(r.molar_densities, x, strict=True)]
    pressure = [(s.pressure-p)/(R*t*d) for s, d in zip(liquids, r.molar_densities, strict=True)]
    a, b = (s.log_fugacity_coefficient for s in liquids)
    if a is None or b is None:
        failures.append(key + "/missing-fugacity")
        return None
    drops = [math.log(x[0][i]*liquids[0].pressure/(x[1][i]*liquids[1].pressure)) + value(a[i]) - value(b[i])
             for i in range(4)]
    floors = {(row.phase, row.index): f for row, f in zip(c.rows, e.row_floor, strict=True)
              if row.kind == _core.RowKind.Chemical}
    limits = [sum((ROW / (r.amounts[j]*x[j][i]) if r.amounts else ROW) + floors[j, i] for j in range(2))
              for i in range(4)]
    volts = value(r.electric_potential_difference_v)
    v = min(limits[2:])*R*t/F
    volumes = liquids[0].partial_molar_volume
    dvol = None if volumes is None else sum(z*value(u) for z, u in zip(x[1], volumes, strict=True))-1/r.molar_densities[1]
    evidence.observe(key + "/closure", distance=distance, pressure=pressure, D_m3_mol=dvol, drops=drops, limits=limits,
                     V=volts, v=v, sign_resolved=abs(volts) > v)
    if not all(abs(d) <= ROW for d in pressure):
        failures.append(key + "/pressure")
    residuals = [*drops[:2], drops[2]-volts*F/(R*t), drops[3]+volts*F/(R*t), sum(drops[2:])]
    if not all(abs(d) <= limit for d, limit in zip(residuals, [*limits, sum(limits[2:])], strict=True)):
        failures.append(key + "/transfer")
    return _Pair(r, e, volts, v)


def _differences(a: _Pair, b: _Pair, evidence: Any, key: str, inputs: tuple[float, ...] = ()) -> list[str]:
    """Compare in declaration order. Flash inputs are x[0:8], both densities and voltage."""
    failures = []
    for field, left, right, ea, eb, scale, extra in (
        ("x", a.state.mole_fractions, b.state.mole_fractions, a.errors.composition, b.errors.composition, 1., inputs[:8]),
        ("rho", a.state.molar_densities, b.state.molar_densities, a.errors.densities, b.errors.densities, None, inputs[8:10]),
        ("P", [value(a.state.pressure)], [value(b.state.pressure)], [a.errors.pressure], [b.errors.pressure], P, ()),
    ):
        for i, (x, y, ex, ey) in enumerate(zip(left, right, ea, eb, strict=True)):
            limit = max(ROW*max(abs(x), abs(y)), STATE*(scale or max(abs(x), abs(y))))
            radius = ex.absolute + ey.absolute + (extra[i] if extra else 0.)
            name = f"{key}/{field}/{i}"
            evidence.compare(name, x, y, difference=abs(x-y), strict=limit, radius=radius)
            if abs(x-y) > limit:
                if inputs and field == "x" and radius > 1e-9:
                    failures.append(name + "/undecided")
                elif not abs(x-y) <= radius:
                    failures.append(name)
    delta = abs(a.volts-b.volts)
    v_input = inputs[-1] if inputs else 0.
    evidence.observe(key + "/voltage", difference=delta, allowance=a.allowance+b.allowance, input_v=v_input)
    if not delta <= a.allowance+b.allowance+v_input:
        failures.append(key + "/voltage")
    return failures


def _split_problem(r: eq.EquilibriumResult) -> tuple[eq.Problem, list[float], float]:
    x, y = r.phase_mole_fractions(0), r.phase_mole_fractions(1)
    feed = [(a+b)/2 for a, b in zip(x, y, strict=True)]
    salt = (feed[2]+feed[3])/2
    change = max(abs(salt-z) for z in feed[2:])
    feed[2] = feed[3] = salt
    phases = [eq.Phase(name, kind="liquid", composition_guess=z) for name, z in (("aqueous", x), ("organic", y))]
    return (eq.Problem(T=value(r.temperature), P=value(r.pressure), phases=phases, row_tolerance=ROW,
                       feed=eq.Amounts(dict(zip(SPECIES[:4], feed, strict=True)))), feed, change)


def _check_split(model: Mixture, pair: _Pair, key: str, evidence: Any, failures: list[str]) -> None:
    problem, feed, change = _split_problem(pair.state)
    c = eq.compile_problem(model, problem)
    flash = _pair(model, c, c.solve(), key, evidence, failures)
    if flash is None:
        return
    obs, kind = eq.SolvedStateObservable, eq.SolvedStateObservableKind
    reads = [obs(kind.PhaseMoleFraction, j, i) for j in range(2) for i in range(4)]
    reads += [obs(kind.PhaseMolarDensity, j) for j in range(2)] + [obs(kind.PhaseLogActivity, j, 2) for j in range(2)]
    directions = [eq.SolvedStateActionDirection(0., dp, dn, []) for dp, dn in (
        (0., [1, 0, 0, 0]), (0., [0, 1, 0, 0]), (0., [0, 0, 1, 1]), (1., [0, 0, 0, 0]))]
    batches = eq.solved_state_first_actions(c, flash.state, reads, directions)
    dn = [(e.absolute+math.ulp(z))/2 for e, z in zip(pair.errors.composition[4:], feed, strict=True)]
    radii = [*dn[:2], max(dn[2:])+change, pair.errors.pressure.absolute]
    evidence.observe(key + "/actions", feed=feed, radii=radii, actions=[
        [(str(item.status), item.action, item.diagnostic_message) for item in batch.results] for batch in batches])
    if not all(item.status == eq.SolvedStateActionStatus.Available for batch in batches for item in batch.results):
        failures.append(key + "/actions-unavailable")
        return
    inputs = [0.]*11
    for batch, radius in zip(batches, radii, strict=True):
        actions = [value(item.action) for item in batch.results]
        actions[10:] = [(actions[10]-actions[11])*R*value(pair.state.temperature)/F]
        for i, action in enumerate(actions):
            inputs[i] += abs(action)*radius
    evidence.observe(key + "/propagated", inputs=inputs)
    failures.extend(_differences(pair, flash, evidence, key, tuple(inputs)))


@dataclass
class _Voltage:
    t: float
    volts: float
    v: float
    slope: float
    u: float


def _slope(pair: _Pair, tangent: eq.ArcTangent, j: int, key: str, evidence: Any, failures: list[str]) -> _Voltage | None:
    t, phi = value(pair.state.temperature), pair.state.coordinates[-1]
    expected = -R*t/F*phi  # aqueous pinned, only the organic charge row remains
    if not abs(pair.volts-expected) <= math.ulp(expected):
        failures.append(key + "/charge-dual")
    direction, errors = tangent.direction, tangent.uncertainty
    dt, dp, et, ep = direction[j], direction[-1], errors[j], errors[-1]
    norm = sum(w*x*x for w, x in zip(tangent.metric, direction, strict=True))
    if tangent.rank != 16 or not abs(norm-1) <= ROW:
        failures.append(key + "/tangent")
    if not all(map(math.isfinite, (dt, dp, et, ep))) or abs(dt) <= et:
        failures.append(key + "/unresolved-slope")
        return None
    ratio = dp/dt
    slope = pair.volts/t - R*t/F*ratio
    u = pair.allowance/t + R*t/F*(ep+abs(ratio)*et)/(abs(dt)-et) + math.ulp(slope)
    evidence.observe(key + "/slope", phi=phi, expected=expected, norm=norm, slope=slope, u=u)
    return _Voltage(t, pair.volts, pair.allowance, slope, u)


def _continuity(traces: dict[int, list[_Voltage]], reached: set[int], evidence: Any, failures: list[str]) -> None:
    """Bound undetected jumps conditional on monotone slope within each interval."""
    a, b = traces[-1][0], traces[1][0]
    if abs(a.slope-b.slope) > a.u+b.u:
        failures.append("unresolved start slopes")
        return
    joined = traces[-1][::-1] + traces[1][1:]
    resolved = [(i, b.slope-a.slope) for i, (a, b) in enumerate(zip(joined, joined[1:]))
                if abs(b.slope-a.slope) > a.u+b.u]
    undecided = {k for (i, m), (j, n) in zip(resolved, resolved[1:]) if m*n < 0 for k in range(i, j+1)}
    for sign, points in traces.items():
        peak = max(abs(q.volts) for q in points)
        flip = max(range(1, len(points)-1), key=lambda i: abs(points[i].volts)) if sign in reached else None
        for i, (a, b) in enumerate(zip(points, points[1:])):
            dt, dv = b.t-a.t, b.volts-a.volts
            w = a.v+b.v+abs(dt)*max(a.u, b.u)
            jump = abs(dt)*abs(b.slope-a.slope)+2*w
            low, high = sorted((a.slope*dt, b.slope*dt))
            k = len(traces[-1])-1 + (i if sign > 0 else -i-1)
            key = f"acetate/{sign}/interval/{i}"
            evidence.observe(key, dT=dt, dV=dv, slopes=[a.slope, b.slope], u=[a.u, b.u], W=w, J=jump,
                             reversal=k in undecided, peak=peak)
            if k in undecided or jump >= peak:
                failures.append(key + "/undecided")
            elif not low-w <= dv <= high+w:
                failures.append(key)
            if flip in (i, i+1) and flip is not None:
                q = points[flip]
                changed = dv + (2 if flip == i else -2)*q.volts
                evidence.observe(key + "/negated", index=flip, dV=changed, value_change=2*abs(q.volts))
                if 2*abs(q.volts) <= max(q.v, jump) or low-w <= changed <= high+w:
                    failures.append(key + "/negated-control")


def _check_tangent(model: Mixture, problem: Callable[[float], eq.Problem], pair: _Pair, tangent: eq.ArcTangent,
                   voltage: _Voltage, key: str, evidence: Any, failures: list[str]) -> None:
    c = eq.compile_problem(model, problem(voltage.t))
    d = tangent.direction
    labels = c.coordinate_labels()
    dp = d[labels.index("P / Pa")]/d[c.primal_size]
    exact = [dp, *(d[labels.index(f"ln x[organic,component {i}]")]/d[c.primal_size] for i in range(4)), voltage.slope]
    h = min(.05, .25*(value(pair.state.pressure)-1e4)/abs(dp)) if dp else .05
    differences = []
    for step in (h, h/2):
        samples = []
        for delta in (-step, step):
            cell = eq.compile_problem(model, problem(voltage.t+delta))
            q = _pair(model, cell, cell.solve(), f"{key}/{delta}", evidence, failures)
            if q:
                samples.append(([value(q.state.pressure), *map(math.log, q.state.mole_fractions[4:]), q.volts],
                                [q.errors.pressure.absolute, *(e.chart for e in q.errors.composition[4:]), q.allowance]))
        if len(samples) == 2:
            (a, ea), (b, eb) = samples
            differences.append([((y-x)/(2*step), (ex+ey)/(2*step)) for x, y, ex, ey in zip(a, b, ea, eb, strict=True)])
    if len(differences) == 2:
        for i, (target, (coarse, ec), (fine, ef)) in enumerate(zip(exact, *differences, strict=True)):
            extrapolated = (4*fine-coarse)/3
            allowance = abs(fine-coarse)+(4*ef+ec)/3
            evidence.compare(f"{key}/{i}", target, extrapolated, h=h, coarse=coarse, fine=fine, allowance=allowance)
            if not abs(target-extrapolated) <= allowance:
                failures.append(f"{key}/{i}")


@pytest.mark.release
def test_acetate_control_follows_temperature(evidence: Any) -> None:
    """Numerical extrapolation of the 298.15 K, 1 bar packet with the tabulated coefficients frozen."""
    run = _acetate_case()
    case = run.CASES["ternary"]
    model = run.mixture(case, case["control"])
    r0 = eq.compile_problem(model, run.problem(case["control"], run.feed(case, case["ties"][0]), reacting=False))
    failures: list[str] = []
    reference = _pair(model, r0, r0.solve(), "acetate/R0", evidence, failures)
    assert reference is not None, failures
    x, guess = (reference.state.phase_mole_fractions(i) for i in range(2))
    radii = tuple(e.absolute for e in reference.errors.composition[:4])

    def declared(t: float) -> eq.Problem:
        return _prescribed(t, x, guess)

    traces: dict[int, list[_Voltage]] = {}
    reached: set[int] = set()
    for sign in (-1, 1):
        options = eq.Continuation(parameterization="arclength", initial_axis="temperature", sign=sign,
                                  initial_step=.05, minimum_step=1e-6, maximum_step=.05, max_steps=600,
                                  max_retries_per_step=10, resolution=1e-6, temperature_bounds=(296.65, 299.65),
                                  pressure_bounds=(1e4, 1e8))
        key = f"acetate/{sign}"
        path = eq.continue_equilibrium(model, declared(T), declared(T+sign), options)
        evidence.observe(key, **path.to_dict())
        states = path.states
        ts, ps = [value(r.temperature) for r in states], [value(r.pressure) for r in states]
        if (path.exhausted or path.events or path.turns or path.monitor.scans
                or any(a.trials or a.searches for a in path.attempt_log)):
            failures.append(key + "/work-or-events")
        if len(states) < 2 or len(states) != len(path.tangents):
            failures.append(key + "/incomplete")
            continue
        if abs(ts[0]-T) > ROW*3 or not all(sign*(b-a) > 0 for a, b in zip(ts, ts[1:])):
            failures.append(key + "/temperature")
        middle = None
        if path.success and path.stop == eq.ContinuationStop.reached_target and len(states) > 2 and abs(ts[-1]-T-sign) <= ROW*3:
            reached.add(sign)
            middle = min(range(1, len(ts)-1), key=lambda i: abs(ts[i]-T-sign/2))
        elif not (path.stop == eq.ContinuationStop.left_domain and abs(ps[-1]-1e4) <= ROW*(1e8-1e4)
                  and 296.65 < ts[-1] < 299.65 and all(b < a for a, b in zip(ps, ps[1:]))):
            failures.append(key + "/termination")
        points: list[_Voltage] = []
        previous = None
        for i, (r, tangent) in enumerate(zip(states, path.tangents, strict=True)):
            node = f"{key}/{i}"
            c = eq.compile_problem(model, declared(ts[i]))
            inputs = radii if i == 0 else ()
            pair = _pair(model, c, r, node, evidence, failures, path=True, prescribed_errors=inputs)
            cold = _pair(model, c, c.solve(), node + "/cold", evidence, failures, prescribed_errors=inputs)
            if pair is None:
                continue
            dec = r.declaration
            if not (dec and not dec.temperature.free and dec.temperature.value == ts[i] and dec.pressure.free
                    and c.charge_row_count == 1 and not r.amounts
                    and all(abs(a-b) <= STATE for a, b in zip(x, r.phase_mole_fractions(0), strict=True))):
                failures.append(node + "/chart")
            if cold:
                failures.extend(_differences(pair, cold, evidence, node + "/cold"))
                if previous:
                    shifted = _differences(previous, cold, evidence, node + "/shifted-control")
                    if not any(not name.endswith("/voltage") for name in shifted):
                        failures.append(node + "/shifted-control")
            if previous:
                if abs(ps[i]-ps[i-1]) <= pair.errors.pressure.absolute+previous.errors.pressure.absolute:
                    failures.append(node + "/unresolved-pressure-change")
            if i == 0:
                failures.extend(_differences(pair, reference, evidence, node + "/R0"))
                if abs(ps[i]-P) > pair.errors.pressure.absolute:
                    failures.append(node + "/start-pressure")
            if i == len(states)-1 or i == middle or (i == 0 and sign == -1):
                _check_split(model, pair, node + "/split", evidence, failures)
            slope = _slope(pair, tangent, c.primal_size, node, evidence, failures)
            if slope:
                points.append(slope)
                if i == middle:
                    _check_tangent(model, declared, pair, tangent, slope, node + "/tangent", evidence, failures)
            if sign in reached and i == len(states)-1:
                frozen = -R*T/F*r.coordinates[-1]
                evidence.observe(node + "/frozen-control", frozen=frozen, V=pair.volts, v=pair.allowance)
                if not abs(frozen-pair.volts) > pair.allowance:
                    failures.append(node + "/frozen-control")
            previous = pair
        if len(points) == len(states):
            traces[sign] = points
    if len(traces) == 2:
        _continuity(traces, reached, evidence, failures)
    assert reached and not failures, failures
