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
