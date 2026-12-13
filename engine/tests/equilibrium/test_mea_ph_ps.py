"""Reacting MEA PH/PS on the frozen manufactured packet (tools/fixtures/mea-cp.json.gz, liquid, five reactions, six ions
without records) at 1 bar. Its MEA record is anchored at h = s = 0 at 313.15 K, so H and S are anchor-relative. H and S
of the driven TP state recover it from a start 4 K above, inside every record and reaction-law interval; dT/dH and
dT/dS match 1/(N_f c_P,eq) and T/(N_f c_P,eq) from a separately compiled driven-TP apparent Cp."""

from typing import Any

import pytest

import epcsaft
from epcsaft import _core as c
from tests.native_inputs import decode, mea_cp, same

DATA = mea_cp()
MODEL = c.HelmholtzModel(epcsaft.Parameters.from_mapping(DATA["parameters"])._native, [], decode(DATA["thermochemistry"]))
K = c.SolvedStateObservableKind
Observable = c.SolvedStateObservable


def problem(T: Any) -> Any:
    p = decode(DATA["observations"][0]["fields"]["problem"])
    p.temperature = T if isinstance(T, c.FreeValue) else c.FreeValue.fixed(T)
    pressure = p.pressure
    pressure.value = 1e5
    p.pressure = pressure
    return p


def read(p: Any, r: Any, observables: Any, direction: Any = None) -> Any:
    d = direction or c.SolvedStateActionDirection(0, 0, [0] * 9, [])
    items = c.solved_state_actions(c.compile_problem(MODEL, p), r, c.SolvedStateActionRequest(observables, [d])).results
    assert all(x.status == c.SolvedStateActionStatus.Available for x in items), [x.diagnostic_message for x in items]
    return items


@pytest.mark.application
@pytest.mark.parametrize("T", [298.15, 318.15])
@pytest.mark.parametrize("h", [True, False])
def test_mea_ph_ps(T: float, h: bool, evidence: Any) -> None:
    tp = problem(T)
    ref = c.solve_equilibrium(MODEL, tp)
    assert ref.success, ref.message
    H, s = (x.value for x in read(tp, ref, [Observable(K.SystemEnthalpy), Observable(K.PhaseProperty, 0, 0, c.PropertyObservable.TotalEntropy)]))
    q = problem(c.FreeValue.variable(T + 4.0))
    if h:
        q.enthalpy_j = H
    else:
        q.entropy_j_per_k = ref.amounts[0] * s
    r = c.solve_equilibrium(MODEL, q)
    if T == 298.15 and not h:
        system = c.compile_problem(MODEL, tp)
        estimate = c.equilibrium_numerical_estimates(MODEL, r).temperature
        evidence.observe("MEA/molar-basis", feed_mol=system.feed_total, fluid_mol=ref.fluid_amount_mol,
                         phase_fractions=ref.phase_fractions, feed_composition=ref.feed_composition,
                         phase_composition=ref.mole_fractions, entropy_j_per_k=q.entropy_j_per_k,
                         temperature_K=r.temperature, temperature_error_estimate_K=estimate.absolute,
                         row_residual=r.convergence.residual)
        assert ref.fluid_amount_mol == pytest.approx(8.929778, abs=0.5e-6, rel=0.0)
        assert ref.phase_fractions == [1.0]
        assert ref.feed_composition == system.feed_composition
        assert ref.feed_composition[1] == pytest.approx(0.1076684, abs=0.5e-7, rel=0.0)
        assert ref.mole_fractions[1] == pytest.approx(0.0333178, abs=0.5e-7, rel=0.0)
        assert r.temperature is not None and estimate.available and abs(r.temperature - T) <= estimate.absolute
        q.entropy_j_per_k = None
        q.entropy_j_per_mol_k = s
        with pytest.raises(ValueError, match="conserves total moles"):
            c.compile_problem(MODEL, q)
        q.entropy_j_per_mol_k = None
        q.entropy_j_per_k = ref.amounts[0] * s
    assert r.success and r.temperature is not None, r.message
    assert r.temperature == pytest.approx(T, rel=1e-8)
    assert r.amounts == pytest.approx(ref.amounts, rel=1e-8)
    assert r.mole_fractions == pytest.approx(ref.mole_fractions, rel=1e-8)
    assert max(map(abs, r.classified_residuals)) <= 1e-10
    # Density-basis affinity A_r/RT = sum_i nu_ri (chemical row i): the moiety and charge multipliers cancel on nu.
    rows = c.compile_problem(MODEL, q).rows
    for reaction in q.reactions:
        affinity = sum(reaction.stoichiometry[row.index] * value
                       for row, value in zip(rows, r.residuals, strict=True) if row.kind == c.RowKind.Chemical)
        assert abs(affinity) <= 1e-10
    driven = problem(r.temperature)
    cp = read(driven, c.solve_equilibrium(MODEL, driven), [Observable(K.EquilibriumIsobaricHeatCapacity)])[0].value
    feed = sum(q.feed.values)
    target = (c.SolvedStateActionDirection(0, 0, [0] * 9, [], enthalpy_j=1.0) if h
              else c.SolvedStateActionDirection(0, 0, [0] * 9, [], entropy_j_per_k=1.0))
    action, expected = read(q, r, [Observable(K.Temperature)], target)[0].action, (1.0 if h else r.temperature) / (feed * cp)
    print(f"MEA {'PH' if h else 'PS'} {T} K: T error {abs(r.temperature - T) / T:.3g}, rows "
          f"{max(map(abs, r.classified_residuals)):.3g}, dT {action!r}, 1/(N_f c_P,eq) form {expected!r}, error {abs(action / expected - 1):.3g}")
    assert action == pytest.approx(expected, rel=1e-6)


@pytest.mark.application
def test_reacting_liquid_disappearance(evidence: Any) -> None:
    p = problem(393.15)
    p.pressure = c.FreeValue.fixed(20_000.0)
    p.phases = []
    p.topology_declared = False
    options = c.StabilityOptions()
    p.discovery = options

    vapor = c.solve_equilibrium(MODEL, p)
    assert vapor.success and vapor.phase_count == 1, vapor.message
    assert vapor.declaration is not None and vapor.declaration.phases[0].kind == c.PhaseKind.Vapor
    assert vapor.convergence.residual <= 1e-10
    same(evidence, "reacting-liquid-disappearance/G-over-RT", vapor.objective, -1623.3987752965754,
         atol=0.0, rtol=1e-10, reference_method="declared vapor on frozen standards")
    same(evidence, "reacting-liquid-disappearance/vapor-density", vapor.molar_densities[0], 6.127246253791415,
         atol=0.0, rtol=1e-10, reference_method="declared vapor on frozen standards")
    assert max(abs(vapor.amounts[0] * x - n) for x, n in zip(vapor.mole_fractions, p.feed.values, strict=True)) <= 1e-10 * vapor.amounts[0]
    discovery = vapor.discovery
    assert discovery is not None
    assert sum(report.descent == "no_witness" for report in discovery.rounds) == 2

    options.trial_budget = int(discovery.work["trial_invocations"]) - 1
    p.discovery = options
    limited = c.solve_equilibrium(MODEL, p)
    partial = limited.discovery
    assert not limited.success and partial is not None and partial.candidate.success
    candidate = partial.candidate.declaration
    assert candidate is not None and candidate.phases[0].kind == c.PhaseKind.Liquid
    searched = partial.rounds[-1]
    assert not searched.completed and searched.descent == "undecided"
    assert "trial budget exhausted" in limited.message
    assert any(state.success and state.phase_count == 1 and state.declaration is not None
               and state.declaration.phases[0].kind == c.PhaseKind.Vapor for state in partial.declarations)


@pytest.mark.application
@pytest.mark.parametrize("chart", ["TP", "PH", "PS"])
def test_mea_anchored_pair(chart: str, evidence: Any) -> None:
    """Carbon dioxide and solvent dispersion energies on the same one-bar liquid branch."""
    from copy import deepcopy
    from tests.equilibrium.test_reference_calorics import _checked, _refine

    temperature = 318.15
    base = problem(temperature)
    solved = c.solve_equilibrium(MODEL, base)
    assert solved.success, solved.message
    target = K.SystemEntropy if chart == "PS" else K.SystemEnthalpy
    obs = [Observable(K.Temperature), Observable(K.PhaseMoleFraction, 0, 1), Observable(target),
           *[Observable(K.PhaseComponentAmount, 0, i) for i in range(9)],
           *[Observable(K.PhaseLogActivity, 0, i) for i in range(9)]]
    value = read(base, solved, [obs[2]])[0].value
    family = c.ParameterFamily.DispersionEnergyOverK
    slots = (0, 2)
    active = [c.ActiveParameter(family, [i]) for i in slots]
    axes = [c.SolvedStateActionDirection(0, 0, [0] * 9, v) for v in ([1, 0], [0, 1])]

    def rebuild(index: int, step: float) -> Any:
        doc = deepcopy(DATA["parameters"])
        coefficients = doc["components"][slots[index]]["coefficients"]
        energy = next(x for x in coefficients if x["family"] == "dispersion_energy_over_k")
        energy["value"]["magnitude"] += step
        model = c.HelmholtzModel(epcsaft.Parameters.from_mapping(doc)._native, active, decode(DATA["thermochemistry"]))
        p = problem(temperature if chart == "TP" else c.FreeValue.variable(temperature + 1))
        if chart == "PH":
            p.enthalpy_j = value
        elif chart == "PS":
            p.entropy_j_per_k = value
        r = c.solve_equilibrium(model, p)
        assert r.success and r.temperature is not None and r.phase_count == 1 and min(r.mole_fractions) > 0, r.message
        assert model.state(r.temperature, r.molar_densities[0], r.mole_fractions).pressure_density_derivative > 0
        return model, p, r, c.compile_problem(model, p)

    def action(case: Any, *ds: Any) -> Any:
        _, _, r, compiled = case
        return c.solved_state_actions(compiled, r, c.SolvedStateActionRequest(obs, ds))

    center = rebuild(0, 0.0)
    model, p, r, compiled = center
    name = f"MEA/{chart}"
    first = [_checked(action(center, d))[0] for d in axes]
    pair = _checked(action(center, *axes))[0]
    swapped = _checked(action(center, *reversed(axes)))[0]
    for i in (0, 1):
        same(evidence, f"{name}/symmetry-{i}", pair[i], swapped[i], 1e-12, 1e-10)

    # Independently differentiate nu ln(a_rho) = ln K + nu [ln(phi*) + ln(P/RT)]
    # on the pure-water pressure chart. Include the solved T curvature on PH/PS.
    def transfer(*directions: Any) -> list[float]:
        phi = model.pressure_actions(r.temperature, r.pressure, [0, 0, 1, 0, 0, 0, 0, 0, 0],
                                     c.DensityBranch.Liquid, [c.PropertyObservable.LogFugacityCoefficient], directions)
        return [float(x.action) for x in phi.results]

    motions = [c.PressureActionDirection(first[j][0], 0, [0] * 9, [c.ParameterActionDirection(family, [i], 1)])
               for j, i in enumerate(slots)]
    thermal = transfer(c.PressureActionDirection(1, 0, [0] * 9))
    balances = ([0, 4, 5, 6], [1, 3, 4], [2, 5, 6, 7, 8])
    for j, result in enumerate([*first, pair]):
        dt, _, heat, *rest = result
        amounts, chemical = rest[:9], rest[9:]
        phi = transfer(motions[j]) if j < 2 else [a + b * dt for a, b in zip(transfer(*motions), thermal)]
        product = first[0][0] * first[1][0] if j == 2 else 0.0
        for law in p.reactions:
            t, k = r.temperature, law.correlation
            source = dt * (-k.b / t**2 + k.c / t + k.d) + product * (2 * k.b / t**3 - k.c / t**2)
            residual = sum(nu * (a - b + dt / t - product / t**2)
                           for nu, a, b in zip(law.stoichiometry, chemical, phi)) - source
            same(evidence, f"{name}/{j}/chemical-{law.name}", residual, 0.0, 1e-12, 1e-10)
        for i, indices in enumerate(balances):
            same(evidence, f"{name}/{j}/balance-{i}", sum(amounts[k] for k in indices), 0.0,
                 1e-12 * compiled.feed_total, 1e-10)
        charge = sum(z * x for z, x in zip([0, 0, 0, 1, -1, -1, -2, 1, -1], amounts))
        same(evidence, f"{name}/{j}/charge", charge, 0.0, 1e-12 * compiled.feed_total, 1e-10)
        if chart != "TP":
            scale = compiled.feed_total * epcsaft.GAS_CONSTANT_J_PER_MOL_K * (r.temperature if chart == "PH" else 1)
            same(evidence, f"{name}/{j}/caloric", heat, 0.0, 1e-12 * scale, 1e-10)

    steps = [0.5, 0.25, 0.125]
    for j in range(2):
        neighbors = [rebuild(j, sign * h) for h in steps for sign in (1, -1)]
        near = [action(case, axes[1 - j]) for case in neighbors]
        estimates = [c.equilibrium_numerical_estimates(m, state) for m, _, state, _ in neighbors]
        for order, exact in ((1, first[j]), (2, pair)):
            samples = [_checked(batch, values=order == 1) for batch in near]
            for i in ([1, 2] if chart == "TP" else [0, 1]):
                # Project the endpoint residual through the native physical-output Jacobian.
                # A normwise condition estimate can swamp the small TP amine response.
                bounds = []
                for (v, error), estimate in zip(samples, estimates):
                    if order == 1 and i < 2:
                        radius = estimate.temperature if i == 0 else estimate.composition[1]
                        assert radius.available, radius.cause
                        error = radius.absolute / max(abs(v[i]), abs(exact[i]))
                    bounds.append((v[i], error))
                _refine(evidence, f"{name}/axis-{j}/order-{order}/observable-{i}", exact[i], steps,
                        list(zip(bounds[::2], bounds[1::2])), abs(exact[i]))
