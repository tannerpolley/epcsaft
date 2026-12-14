"""Record-anchored calorics on a referenced reactive state (EqID: reference_species_calorics).

Identical ethane 2A ⇌ B: A carries an ideal-gas record, B has none and is completed from the
EOS-basis reaction enthalpy and heat capacity. The oracle takes C' and C'' from the pure-fluid
identities RT² dΛ/dT = -(h_res + RT) and d²Λ/dT² = -(cp_res + R)/(RT²) + 2(h_res + RT)/(RT³),
not from the Engine's reference ladder.
"""
import math
from typing import Any

import pytest

from epcsaft import (
    ActiveParameter, GAS_CONSTANT_J_PER_MOL_K as R, ParameterFamily, IdealCorrelation, IdealInterval, IdealPolynomial, Mixture,
    PropertyObservable as Property, Pure,
)
from epcsaft.equilibrium import (
    Problem, SolvedStateActionDirection as Direction, SolvedStateActionRequest,
    SolvedStateActionStatus as Status, SolvedStateObservable, SolvedStateObservableKind as Kind,
    compile_problem, solve_equilibrium, solved_state_actions, solved_state_first_actions,
)
from tests.native_inputs import A_RECORD, CP_A, DIMER_LAW, ETHANE, aqueous_electrolyte, dimer_problem, ionic_problem, parameters, records, same, twin_ethane

T0, P0 = 260.0, 3.0e6
H, CP = (SolvedStateObservable(Kind.PhaseProperty, 0, 0, p) for p in (Property.TotalEnthalpy,
                                                                     Property.TotalIsobaricHeatCapacity))
AMOUNT = SolvedStateObservable(Kind.PhaseAmount, 0)
LN_A = SolvedStateObservable(Kind.PhaseLogActivity, 0, 0)


def _values(model: Mixture, problem: Problem, observables: list[SolvedStateObservable],
            direction: Direction) -> list[Any]:
    result = solve_equilibrium(model, problem)
    assert result.success, result.message
    return list(solved_state_actions(compile_problem(model, problem), result,
                                     SolvedStateActionRequest(observables, [direction])).results)


@pytest.mark.parametrize("reference_pressure", [None, 5.0e6])
def test_reference_calorics_recover_pure_fluid_chain(evidence: Any, reference_pressure: float | None) -> None:
    """Frozen h and cp: omitting C' (source Δh), C'', the source ΔCp l2 or a density/pressure RT
    shift each moves h or cp by >1 J/mol or >0.1 J/(mol K)."""
    t, rt = T0, R * T0
    pure = Pure(parameters((ETHANE,)))
    system = pure.state(t, P=P0, phase="liquid")
    ref = pure.state(t, P=reference_pressure or P0, phase="liquid")
    assert ref.residual_isobaric_heat_capacity is not None and system.residual_isobaric_heat_capacity is not None
    lam1 = -(ref.residual_enthalpy + rt) / (rt * t)
    lam2 = -(ref.residual_isobaric_heat_capacity + R) / (rt * t) + 2 * (ref.residual_enthalpy + rt) / (rt * t * t)
    l1 = -DIMER_LAW.b / t**2 + DIMER_LAW.c / t + DIMER_LAW.d
    l2 = 2 * DIMER_LAW.b / t**3 - DIMER_LAW.c / t**2
    c1, c2 = -lam1, -lam2  # C = Δν Λ with Δν = -1
    dt = t - 300.0
    h_a, cp_a = CP_A[0] * dt + CP_A[1] * dt * dt / 2, CP_A[0] + CP_A[1] * dt
    h_b = 2 * (h_a - rt) + rt * t * (l1 + c1) + rt
    cp_b = 2 * (cp_a - R) + 2 * rt * (l1 + c1) + rt * t * (l2 + c2) + R
    model = twin_ethane(A_RECORD, [])
    result = solve_equilibrium(model, dimer_problem(t, reference_pressure))
    assert result.success, result.message
    x_a, x_b = result.mole_fractions
    items = _values(model, dimer_problem(t, reference_pressure), [H, CP], Direction(0.0, 0.0, [0.0, 0.0], []))
    name = f"reference-calorics/{'system' if reference_pressure is None else 'fixed'}"
    inputs = {"T_K": t, "P_Pa": P0, "P_ref_Pa": reference_pressure}
    same(evidence, name + "/h", items[0].value, x_a * h_a + x_b * h_b + system.residual_enthalpy,
         rtol=1e-9, atol=1e-6, inputs=inputs)
    same(evidence, name + "/cp", items[1].value, x_a * cp_a + x_b * cp_b + system.residual_isobaric_heat_capacity,
         rtol=1e-9, atol=1e-8, inputs=inputs)


def test_reference_enthalpy_actions_match_resolves_and_gibbs_helmholtz(evidence: Any) -> None:
    """Feed and T actions of nH equal centered re-solves, and the apparent partial enthalpy
    satisfies h_A - d(nH)/dn_A = RT² d ln f_A/dT at fixed P and feed (the absorption heat)."""
    model = twin_ethane(A_RECORD, [])
    problem = dimer_problem(T0, None)
    result = solve_equilibrium(model, problem)
    assert result.success, result.message
    compiled = compile_problem(model, problem)
    feed, thermal = solved_state_first_actions(compiled, result, [H, AMOUNT, LN_A], [
        Direction(0.0, 0.0, [1.0, 0.0], []), Direction(1.0, 0.0, [0.0, 0.0], [])])
    assert all(item.status == Status.Available for item in feed.results + thermal.results)
    h, n, dh, dn, th, tn, t_ln_a = (math.nan if v is None else v for v in (  # all Available, asserted above
        feed.results[0].value, feed.results[1].value, feed.results[0].action, feed.results[1].action,
        thermal.results[0].action, thermal.results[1].action, thermal.results[2].action))
    partial, heat = n * dh + h * dn, n * th + h * tn
    dt = T0 - 300.0
    h_a = CP_A[0] * dt + CP_A[1] * dt * dt / 2
    inputs = {"T_K": T0, "P_Pa": P0}
    same(evidence, "reference-calorics/gibbs-helmholtz", h_a - partial,
         R * T0 * T0 * t_ln_a + R * T0, rtol=1e-8, atol=0.0, inputs=inputs)

    def extensive(temperature: float, extra: float) -> float:
        values = _values(model, dimer_problem(temperature, None, {"s0": 2.0 + extra, "s1": 0.2}), [H, AMOUNT],
                         Direction(0.0, 0.0, [0.0, 0.0], []))
        return float(values[0].value * values[1].value)

    for label, action, step, shift in (("feed", partial, 0.2, (0.0, 1.0)), ("T", heat, 0.05, (1.0, 0.0))):
        coarse, fine = ((extensive(T0 + s * shift[0], s * shift[1]) - extensive(T0 - s * shift[0], -s * shift[1]))
                        / (2 * s) for s in (2 * step, step))
        # O(step^2) toward the action above re-solve rounding (a few ulps of nH over the step; along the feed
        # nH is linear here to rounding, so its truncation is below this floor at every step on both starts)
        assert abs(fine - action) <= max(abs(coarse - action) / 2, 16 * math.ulp(n * h) / step)
        same(evidence, f"reference-calorics/d(nH)/{label}/resolve", action, fine, rtol=1e-6, atol=0.0,
             inputs={**inputs, "step": step})


@pytest.mark.parametrize("reference_pressure", [None, 5.0e6])
def test_reference_enthalpy_pressure_action_matches_resolves(evidence: Any, reference_pressure: float | None) -> None:
    """d(nH)/dP equals centred pressure re-solves (O(step^2) shown). A system-pressure row moves the
    completed species' h with P through d(Delta_r h_rho)/dP = RT^2 d2C/dTdP; without it the action
    misses the pure-liquid v - T dv/dT of the reference."""
    model = twin_ethane(A_RECORD, [])

    def extensive(pressure: float, *direction: Direction) -> float:
        problem = dimer_problem(T0, reference_pressure, pressure=pressure)
        result = solve_equilibrium(model, problem)
        assert result.success, result.message
        h, n = solved_state_actions(compile_problem(model, problem), result, SolvedStateActionRequest(
            [H, AMOUNT], list(direction) or [Direction(0.0, 0.0, [0.0, 0.0], [])])).results
        assert h.status == n.status == Status.Available, h.diagnostic_message
        hv, nv, dh, dn = (math.nan if v is None else v for v in (h.value, n.value, h.action, n.action))
        return hv * nv if not direction else nv * dh + hv * dn

    action = extensive(P0, Direction(0.0, 1.0, [0.0, 0.0], []))
    coarse, fine = ((extensive(P0 + s) - extensive(P0 - s)) / (2 * s) for s in (4.0e5, 2.0e5))
    assert abs(fine - action) <= abs(coarse - action) / 2  # O(step^2) toward the action
    same(evidence, f"reference-calorics/{'system' if reference_pressure is None else 'fixed'}/d(nH)/P/resolve",
         action, (4 * fine - coarse) / 3, rtol=1e-6, atol=0.0,
         inputs={"T_K": T0, "P_Pa": P0, "P_ref_Pa": reference_pressure, "steps": [4.0e5, 2.0e5]})


def test_reference_calorics_preserve_residuals_without_consistent_anchors() -> None:
    # Driven higher caloric actions are falsified natively by F1/F3/F4/F5;
    # the superseded blanket order-refusal assertions are deliberately retired.
    problem = dimer_problem(T0, None)
    residual = SolvedStateObservable(Kind.PhaseProperty, 0, 0, Property.ResidualEnthalpy)
    for record in ((A_RECORD, A_RECORD), ([], [])):  # overdetermined-inconsistent; element gauge undetermined
        other = twin_ethane(*record)
        solved = solve_equilibrium(other, problem)
        item = solved_state_actions(compile_problem(other, problem), solved, SolvedStateActionRequest(
            [H, residual], [Direction(0.0, 0.0, [0.0, 0.0], [])])).results
        assert item[0].status == Status.ReferenceUnavailable and item[0].value is None
        assert item[1].status == Status.Available and item[1].value is not None


@pytest.mark.parametrize("empty", [False, True])
def test_missing_reacting_anchor_identifies_the_requested_basis(empty: bool) -> None:
    from epcsaft import StatePoint, StatePointError

    model = twin_ethane([], [])
    if not empty:
        model = Mixture(model.parameters)
    problem = dimer_problem(T0, None)
    point = StatePoint(model, temperature=T0, pressure=P0, feed=problem.feed, phase=problem.phases,
                       neutral_reference=problem.neutral_reference, reactions=problem.reactions)
    with pytest.raises(StatePointError, match="species s0 entropy on NonFormation basis"):
        _ = point.entropyNF
    assert math.isfinite(point.residualGibbsEnergy)


def test_reference_parameter_enthalpy_actions_match_resolves(evidence: Any) -> None:
    """Case N referenced d(nH)/dtheta actions agree with rebuilt-model Richardson ladders."""
    base = dimer_problem(T0, None)
    cases = (
        ("kij", [ActiveParameter(ParameterFamily.Kij, (1, 2))], [1.0], 1.0e-4),
        ("tied-epsilon", [ActiveParameter(ParameterFamily.DispersionEnergyOverK, (0,)),
                           ActiveParameter(ParameterFamily.DispersionEnergyOverK, (1,))], [1.0, 1.0], 0.05),
    )

    def rebuilt(label: str, shift: float, active: list[ActiveParameter]) -> Mixture:
        if label == "kij":
            params = parameters((ETHANE, ETHANE), [("k_ij", (0, 1), shift)])
        else:
            components = tuple((*ETHANE[:3], ETHANE[3] + shift) for _ in range(2))
            params = parameters(components, [("k_ij", (0, 1), 0.0)])
        return Mixture(params, thermochemistry=records(A_RECORD, []),
                       active_parameters=active)

    fraction = SolvedStateObservable(Kind.PhaseMoleFraction, 0, 1)
    for label, active, parameter_direction, step in cases:
        model = rebuilt(label, 0.0, active)
        result = solve_equilibrium(model, base)
        assert result.success, result.message
        direction = Direction(0.0, 0.0, [0.0, 0.0], parameter_direction)
        batch = solved_state_first_actions(compile_problem(model, base), result, [H, AMOUNT, fraction], [direction])[0]
        h, n, composition = batch.results
        assert all(item.status == Status.Available for item in batch.results)
        assert h.value is not None and h.action is not None and n.value is not None and n.action is not None
        action = n.value * h.action + h.value * n.action

        def shifted(shift: float) -> tuple[float, float]:
            values = _values(rebuilt(label, shift, active), base, [H, AMOUNT, fraction],
                             Direction(0.0, 0.0, [0.0, 0.0], [0.0] * len(active)))
            assert all(item.status == Status.Available and item.value is not None for item in values)
            return float(values[0].value * values[1].value), float(values[2].value)

        slopes = [tuple((a - b) / (2.0 * step_size) for a, b in zip(shifted(step_size), shifted(-step_size)))
                  for step_size in (2.0 * step, step)]
        coarse, fine = (slope[0] for slope in slopes)
        richardson = (4.0 * fine - coarse) / 3.0
        assert abs(fine - action) <= abs(coarse - action) / 2.0
        same(evidence, f"reference-calorics/enthalpy-parameter/system/{label}/d(nH)/dtheta", action, richardson,
             rtol=1e-6, atol=0.0,
             inputs={"T_K": T0, "P_Pa": P0, "steps": [2.0 * step, step], "coarse": coarse, "fine": fine})

        if label == "kij":
            assert composition.action is not None
            same(evidence, f"reference-calorics/composition-parameter/system/{label}/dx/dtheta", composition.action,
                 (4.0 * slopes[1][1] - slopes[0][1]) / 3.0, rtol=1e-6, atol=0.0,
                 inputs={"T_K": T0, "P_Pa": P0, "steps": [2.0 * step, step]})


@pytest.mark.parametrize("reference_pressure", [None, 2.0e5])
def test_ionic_reference_calorics_reproduce_native_rows_and_resolves(
    evidence: Any, reference_pressure: float | None,
) -> None:
    """Aqueous NaCl, H2O ⇌ Na+ + Cl-: water carries a record, the ions are completed up to the
    charge gauge. The installed wheel reproduces the native total h and cp rows, and the
    equilibrium heat capacity d(nH)/dT|_P, which carries the ionic second slope, equals
    centered re-solves."""
    water = [IdealInterval(200.0, 500.0, True, True, IdealCorrelation(
        IdealPolynomial([33.59], 298.15, -241826.0, 188.83), 1.0e5))]
    model = Mixture(aqueous_electrolyte(), thermochemistry=records(water, [], []))
    zero = Direction(0.0, 0.0, [0.0, 0.0, 0.0], [])
    items = _values(model, ionic_problem(298.15, 1.0e5, reference_pressure), [H, CP], zero)
    name = f"reference-calorics/ionic/{'system' if reference_pressure is None else 'fixed'}"
    same(evidence, name + "/h", items[0].value)
    same(evidence, name + "/cp", items[1].value)
    thermal = _values(model, ionic_problem(298.15, 1.0e5, reference_pressure), [H, AMOUNT], Direction(1.0, 0.0, [0.0, 0.0, 0.0], []))
    assert all(item.status == Status.Available for item in thermal)
    h, n, dh, dn = (math.nan if v is None else v for v in (
        thermal[0].value, thermal[1].value, thermal[0].action, thermal[1].action))

    def extensive(temperature: float) -> float:
        values = _values(model, ionic_problem(temperature, 1.0e5, reference_pressure), [H, AMOUNT], zero)
        return float(values[0].value * values[1].value)

    action = n * dh + h * dn
    coarse, fine = ((extensive(298.15 + s) - extensive(298.15 - s)) / (2 * s) for s in (0.1, 0.05))
    assert abs(fine - action) <= abs(coarse - action) / 2  # O(step^2) toward the action
    same(evidence, name + "/d(nH)/T/resolve", action, fine, rtol=1e-6, atol=0.0,
         inputs={"T_K": 298.15, "P_Pa": 1.0e5, "P_ref_Pa": reference_pressure, "step": 0.05})


def test_formation_anchors_on_the_referenced_dimer(evidence: Any) -> None:
    from epcsaft import CaloricBasis, FormationReference, StatePoint, StatePointError, ThermochemistryRecord

    nf = CaloricBasis.NonFormation
    ref_a = FormationReference(nf, nf, "dimer common anchor", 300.0, 1200.0, 3.0)

    def point(ref_b: FormationReference | None, curve_b: list[IdealInterval]) -> StatePoint:
        record = ThermochemistryRecord(1e5, [A_RECORD, curve_b], [ref_a, ref_b])
        model = Mixture(twin_ethane(A_RECORD, []).parameters, thermochemistry=record)
        problem = dimer_problem(T0, None)
        return StatePoint(model, temperature=T0, pressure=P0, feed=problem.feed, phase=problem.phases,
                          neutral_reference=problem.neutral_reference, reactions=problem.reactions)

    compatible = point(None, []).phase("L")
    xa, xb = compatible.fraction
    for name, offset in (("enthalpy", 1200.0), ("entropy", 3.0), ("gibbsEnergy", 1200.0 - T0 * 3.0)):
        same(evidence, f"formation/reacting-dimer/{name}", compatible[name + "F"] - compatible[name + "NF"],
             (xa + 2.0 * xb) * offset, 1e-12, 1e-10)
    inconsistent = point(FormationReference(nf, nf, "different source anchor", 300.0, 2400.0, 6.0), A_RECORD).phase("L")
    with pytest.raises(StatePointError, match="s1 Gibbs energy on Formation basis: incompatible reacting anchor") as e:
        _ = inconsistent.gibbsEnergyF
    evidence.observe("formation/reacting-dimer/incompatible", cause=str(e.value))
    assert math.isfinite(inconsistent.residualGibbsEnergy)

    # Fix B to the already qualified ordinary reaction calorics at T0. The proposed
    # Formation anchor then changes the enthalpy reaction contraction by 100 J/mol.
    assert compatible.state is not None
    rho = compatible.state.molar_density
    species_a = Pure(parameters((ETHANE,)), thermochemistry=records(A_RECORD)).state(T0, rho=1e5 / (R * T0))
    assert species_a.ideal_enthalpy is not None and species_a.ideal_entropy is not None
    h_b = (compatible.enthalpy - compatible.state.residual_enthalpy - xa * species_a.ideal_enthalpy) / xb
    mixing_entropy = -R * sum(x * math.log(x * rho * R * T0 / 1e5) for x in (xa, xb))
    s_b = (compatible.entropy - compatible.state.residual_entropy - mixing_entropy - xa * species_a.ideal_entropy) / xb
    curve = IdealCorrelation(IdealPolynomial(CP_A, T0, h_b, s_b), 1e5)
    contradicted = point(FormationReference(nf, nf, "dimer common anchor", 300.0, 2500.0, 6.0),
                         [IdealInterval(200.0, 400.0, True, True, curve)]).phase("L")
    same(evidence, "formation/reacting-dimer/contradiction-NF", contradicted.gibbsEnergyNF, compatible.gibbsEnergyNF, 1e-12, 1e-10)
    same(evidence, "formation/reacting-dimer/contradiction-S", contradicted.entropyF - contradicted.entropyNF,
         (xa + 2.0 * xb) * 3.0, 1e-12, 1e-10)
    for quantity in ("enthalpyF", "gibbsEnergyF"):
        with pytest.raises(StatePointError, match="supplied records inconsistent with reaction .* on Formation basis") as e:
            contradicted.read(quantity)
        evidence.observe(f"formation/reacting-dimer/contradiction/{quantity}", cause=str(e.value))


def test_reaction_completed_species_checks_supplied_formation_anchor(evidence: Any) -> None:
    from epcsaft import CaloricBasis, FormationReference, StatePoint, StatePointError, ThermochemistryRecord

    nf = CaloricBasis.NonFormation
    problem = dimer_problem(T0, None)

    def point(offset: float, source: str = "dimer anchor") -> StatePoint:
        anchors = [FormationReference(nf, nf, "dimer anchor", 300.0, 1200.0, 3.0),
                   FormationReference(nf, nf, source, 300.0, offset, 6.0)]
        model = Mixture(twin_ethane(A_RECORD, []).parameters,
                        thermochemistry=ThermochemistryRecord(1e5, [A_RECORD, []], anchors))
        return StatePoint(model, temperature=T0, pressure=P0, feed=problem.feed, phase=problem.phases,
                          neutral_reference=problem.neutral_reference, reactions=problem.reactions)

    compatible, contradictory = point(2400.0), point(2500.0)
    xa, xb = compatible.fraction
    same(evidence, "formation/completed-anchor/enthalpy-shift", compatible.enthalpyF - compatible.enthalpyNF,
         xa * 1200.0 + xb * 2400.0, 1e-12, 1e-10)
    same(evidence, "formation/completed-anchor/entropy-shift", contradictory.entropyF - contradictory.entropyNF,
         xa * 3.0 + xb * 6.0, 1e-12, 1e-10)
    for name in ("enthalpyF", "enthalpyNF", "gibbsEnergyF", "gibbsEnergyNF"):
        with pytest.raises(StatePointError, match=r"s1 enthalpy on .* basis: contradictory anchor") as exc:
            contradictory.read(name)
        evidence.observe(f"formation/completed-anchor/{name}", supplied=2500.0, implied=2400.0, cause=str(exc.value))
    incompatible = point(2400.0, "different source anchor")
    with pytest.raises(StatePointError, match=r"s1 enthalpy on .* basis: incompatible reacting anchor"):
        _ = incompatible.enthalpyF


def test_formation_read_ignores_unoccupied_spectator(evidence: Any) -> None:
    from epcsaft import CaloricBasis, FormationReference, StatePoint, ThermochemistryRecord
    from epcsaft.equilibrium import NeutralReference

    nf = CaloricBasis.NonFormation
    anchor = FormationReference(nf, nf, "dimer anchor", 300.0, 1200.0, 3.0)
    problem = dimer_problem(T0, None)

    def point(count: int) -> StatePoint:
        record = ThermochemistryRecord(1e5, [A_RECORD] + [[] for _ in range(count - 1)], [anchor] + [None] * (count - 1))
        pairs = [("k_ij", (i, j), 0.0) for i in range(count) for j in range(i + 1, count)]
        model = Mixture(parameters((ETHANE,) * count, pairs), thermochemistry=record)
        reference = NeutralReference(solvent="s0", solute_molality_ratios={f"s{i}": 1.0 for i in range(1, count)},
                                     standard_molality_mol_per_kg=1.0)
        return StatePoint(model, temperature=T0, pressure=P0, feed=problem.feed, phase=problem.phases,
                          neutral_reference=reference, reactions=problem.reactions)

    binary, ternary = point(2), point(3)
    assert ternary.fraction[-1] == 0.0
    same(evidence, "formation/zero-spectator/NF-enthalpy", ternary.enthalpyNF, binary.enthalpyNF,
         1e-12, 1e-10, composition=ternary.fraction)


def test_species_derived_reaction_uses_species_calorics_on_both_bases(evidence: Any) -> None:
    from epcsaft import CaloricBasis, FormationReference, StatePoint, ThermochemistryRecord
    from epcsaft.equilibrium import Amounts, Phase, Reaction

    nf = CaloricBasis.NonFormation
    anchor = FormationReference(nf, nf, "isomer anchor", 300.0, 1200.0, 3.0)
    model = Mixture(twin_ethane(A_RECORD, A_RECORD).parameters,
                    thermochemistry=ThermochemistryRecord(1e5, [A_RECORD, A_RECORD], [anchor, anchor]))
    phase = StatePoint(model, temperature=T0, pressure=P0, feed=Amounts({"s0": 0.8, "s1": 0.2}),
                       phase=[Phase("L", kind="liquid")], reactions=[Reaction({"s0": -1.0, "s1": 1.0})]).phase("L")
    assert phase.state is not None
    fixed = StatePoint(model, temperature=T0, pressure=P0, fraction=(0.5, 0.5), phase="Liquid")
    same(evidence, "formation/species-derived/composition", phase.fraction[0], 0.5, 1e-12, 1e-12)
    for name in ("enthalpyNF", "gibbsEnergyNF", "enthalpyF", "gibbsEnergyF"):
        same(evidence, f"formation/species-derived/{name}", phase.read(name), fixed.read(name), 1e-12, 1e-10)
    problem = Problem(T=T0, P=P0, feed=Amounts({"s0": 0.8, "s1": 0.2}),
                      phases=[Phase("L", kind="liquid")], reactions=[Reaction({"s0": -1.0, "s1": 1.0})])
    state = solve_equilibrium(model, problem)
    assert state.success, state.message
    law = Direction(0, 0, [0, 0], [], [[1, 0, 0, 0]])
    invalid, thermal = solved_state_first_actions(compile_problem(model, problem), state, [_XB],
                                                  [law, Direction(1, 0, [0, 0], [])])
    result = invalid.results[0]
    assert result.value is not None and result.status == Status.ReferenceUnavailable
    assert "no independent coefficients" in (result.diagnostic_message or "")
    assert thermal.results[0].status == Status.Available


def _checked(batch: Any, values: bool = False) -> tuple[list[float], float]:
    """Propagate the measured central and linear backward errors on the equilibrated chart."""
    assert all(x.status == Status.Available for x in batch.results), [
        (x.status, x.diagnostic_message) for x in batch.results]
    d = batch.diagnostics
    assert d.central_residual <= 1e-10 and d.maximum_linear_residual <= 1e-10
    # One central solve and up to k lower-order solves, each with the same scaled Jacobian.
    k = 0 if values else batch.results[0].order
    print(f"anchored order={k} central={d.central_residual:.9g} backward={d.maximum_linear_residual:.9g}")
    error = d.condition_estimate * (max(d.central_residual, d.central_floor or 0.0, math.ulp(1.0))
                                    + k * max(d.maximum_linear_residual, math.ulp(1.0)))
    return [float(x.value if values else x.action) for x in batch.results], error


def _refine(evidence: Any, name: str, exact: float, steps: list[float],
            samples: list[tuple[tuple[float, float], tuple[float, float]]], scale: float) -> None:
    """Difference on the same liquid branch. Account for error in each of the two subtractions."""
    slopes, noise = [], []
    for h, ((plus, ep), (minus, em)) in zip(steps, samples, strict=True):
        slopes.append((plus - minus) / (2 * h))
        noise.append((math.ulp(plus) + math.ulp(minus) + max(scale, abs(plus)) * ep
                      + max(scale, abs(minus)) * em) / (2 * h))
    coarse, middle, fine = slopes
    # For a centered O(h²) difference, each change estimates three times the finer truncation.
    truncation = abs(fine - middle) / 3
    propagated = noise[2] + (noise[1] + noise[2]) / 3
    # Retain the observed departure from quadratic scaling in the truncation estimate.
    remainder = abs((middle - coarse) / 4 - (fine - middle)) / 3
    band = truncation + remainder + propagated
    evidence.compare(name, model=exact, reference=fine, steps=steps, slopes=slopes, noise=noise,
                     truncation=truncation, remainder=remainder, allowance=band)
    assert abs(fine - middle) <= abs(middle - coarse) / 2 + sum(noise)
    assert math.isfinite(exact) and math.isfinite(band) and abs(exact - fine) <= band < abs(fine)


def _dimer(temperature: float = T0, pressure: float = P0, fixed: float | None = None,
           delta_c: float = 0.0, epsilon: float = 0.0, target: tuple[str, float] | None = None) -> Any:
    from epcsaft.equilibrium import Free, ReactionLogPolynomial

    a = (*ETHANE[:3], ETHANE[3] + epsilon)
    model = Mixture(parameters((a, ETHANE), [("k_ij", (0, 1), 0.0)]), thermochemistry=records(A_RECORD, []),
                    active_parameters=[ActiveParameter(ParameterFamily.Kij, [1, 2]),
                                       ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0])])
    problem = dimer_problem(temperature, fixed, pressure=pressure)
    law = DIMER_LAW
    problem.reactions[0].correlation = ReactionLogPolynomial(
        law.a + law.c * math.log(T0 / law.reference_temperature), law.b, law.c + delta_c, law.d,
        T0, law.temperature_min, law.temperature_max, law.standard_state_id)
    if target:
        problem.T = Free(T0 + 1)
        setattr(problem, target[0], target[1])
    state = solve_equilibrium(model, problem)
    assert state.success and state.phase_count == 1 and min(state.mole_fractions) > 0, state.message
    assert state.temperature is not None
    liquid = model.state(state.temperature, P=pressure, x=state.mole_fractions, phase="liquid")
    assert liquid.pressure_density_derivative > 0
    assert math.isclose(state.molar_densities[0], liquid.molar_density, rel_tol=1e-10)
    return model, compile_problem(model, problem), state


def _action(case: Any, observables: list[SolvedStateObservable], *directions: Direction) -> Any:
    _, system, state = case
    return solved_state_actions(system, state, SolvedStateActionRequest(observables, list(directions)))


_KIJ = Direction(0, 0, [0, 0], [1, 0])
_EPS = Direction(0, 0, [0, 0], [0, 1])
_LAW = Direction(0, 0, [0, 0], [0, 0], [[0, 0, 1, 0]])
_TEMP = Direction(1, 0, [0, 0], [0, 0])
_PRESS = Direction(0, 1e5, [0, 0], [0, 0])
_HSYS, _SSYS, _TSYS = (SolvedStateObservable(k) for k in (Kind.SystemEnthalpy, Kind.SystemEntropy, Kind.Temperature))
_XB = SolvedStateObservable(Kind.PhaseMoleFraction, 0, 1)


def _anchored_isomers(spec: str) -> Any:
    from epcsaft.equilibrium import Free, ReactionLogPolynomial

    model = Mixture(twin_ethane(A_RECORD, A_RECORD).parameters, thermochemistry=records(A_RECORD, A_RECORD),
                    active_parameters=[ActiveParameter(ParameterFamily.Kij, [1, 2])])
    problem = dimer_problem(T0, None, feed={"s0": 0.8, "s1": 0.2})
    problem.reactions[0].stoichiometry = {"s0": -1.0, "s1": 1.0}
    problem.reactions[0].correlation = ReactionLogPolynomial(0, 0, 0, 0, T0, 250, 350, DIMER_LAW.standard_state_id)
    # One mole of identical isomers with K = 1 has x_A = x_B = 1/2.
    liquid = model.state(T0, P=P0, x=[0.5, 0.5], phase="liquid")
    if spec != "TP":
        problem.T = Free(T0 + 1)
        if spec == "PH":
            problem.enthalpy_j = liquid.total_enthalpy
        else:
            problem.entropy_j_per_k = liquid.total_entropy
    state = solve_equilibrium(model, problem)
    assert state.success and state.temperature is not None, state.message
    assert math.isclose(state.temperature, T0, rel_tol=1e-10)
    assert math.isclose(state.mole_fractions[1], 0.5, rel_tol=1e-10)
    return (model, compile_problem(model, problem), state), liquid


@pytest.mark.parametrize("spec", ["TP", "PH", "PS"])
def test_all_anchors_constrain_combined_source_and_eos_actions(spec: str, evidence: Any) -> None:
    from epcsaft import ParameterActionDirection, PressureActionDirection

    case, liquid = _anchored_isomers(spec)
    kij = PressureActionDirection(composition=[0, 0], parameter=[ParameterActionDirection(ParameterFamily.Kij, [1, 2], 1)])
    thermal = PressureActionDirection(temperature=1, composition=[0, 0])

    def transfer(*directions: PressureActionDirection) -> float:
        a, b = case[0].pressure_actions(T0, P0, x=[1, 0], phase="liquid",
                                        observables=[Property.LogFugacityCoefficient], directions=directions).results
        return float(b.action - a.action)

    ck, ctk = transfer(kij), transfer(thermal, kij)
    obs = [_HSYS, _SSYS] if spec == "TP" else [_TSYS]
    good, bad = solved_state_first_actions(case[1], case[2], obs, [
        Direction(0, 0, [0, 0], [1], [[sign * ck, 0, sign * T0 * ctk, 0]]) for sign in (-1, 1)])
    evidence.observe(f"isomers/{spec}/transfer", C_k=ck, C_Tk=ctk,
                     compatible=[i.action for i in good.results], incompatible=[i.action for i in bad.results])
    for item in bad.results:
        assert item.value is not None and item.action is None and item.status == Status.ReferenceUnavailable
    # Symmetry fixes x at first order, so the homogeneous pressure actions give both TP slopes.
    h, s = case[0].pressure_actions(T0, P0, x=[0.5, 0.5], phase="liquid",
                                    observables=[Property.TotalEnthalpy, Property.TotalEntropy], directions=[kij]).results
    cp = liquid.total_isobaric_heat_capacity
    expected = {"TP": [h.action, s.action], "PH": [-h.action / cp], "PS": [-T0 * s.action / cp]}
    for i, (value, ref) in enumerate(zip(_checked(good)[0], expected[spec], strict=True)):
        same(evidence, f"isomers/{spec}/action-{i}", value, ref, 1e-12, 1e-10)


def test_anchored_law_endpoint() -> None:
    case = _dimer(DIMER_LAW.temperature_min)
    _, compiled, state = case
    thermal, pressure = solved_state_first_actions(compiled, state, [_HSYS], [_TEMP, _PRESS])
    result = thermal.results[0]
    assert result.value is not None and result.status == Status.ThermalBoundary and result.action is None
    assert "reaction law" in (result.diagnostic_message or "")
    assert pressure.results[0].status == Status.Available
    # Apparent Cp itself needs the unavailable two-sided H_T.
    cp = _action(case, [SolvedStateObservable(Kind.EquilibriumIsobaricHeatCapacity)], _TEMP).results[0]
    assert cp.status == Status.ThermalBoundary and cp.value is None and cp.action is None


def test_anchored_law_increment(evidence: Any) -> None:
    center = _dimer()
    obs = [_HSYS, _SSYS, _XB]
    law, _ = _checked(_action(center, obs, _LAW))
    thermal = _action(center, obs, _TEMP)
    slopes, _ = _checked(thermal)
    n_b = center[2].amounts[0] * center[2].mole_fractions[1]
    same(evidence, "dimer/dc/xB", law[2], 0.0, 1e-12, 1e-10)
    mixed, _ = _checked(_action(center, obs, _LAW, _TEMP))
    steps = [0.5, 0.25, 0.125]
    tp = [_checked(_action(_dimer(T0 + sign * h), obs, _LAW)) for h in steps for sign in (1, -1)]
    for i, (name, scale) in enumerate((("enthalpy_j", R * T0), ("entropy_j_per_k", R))):
        same(evidence, f"dimer/dc/{name}", law[i], n_b * scale, 1e-12 * n_b * scale, 1e-10)
        _refine(evidence, f"dimer/dTdc/{name}", mixed[i], steps,
                [((u[i], a), (v[i], b)) for (u, a), (v, b) in zip(tp[::2], tp[1::2])], n_b * scale)
        target = name, thermal.results[i].value
        cell = _dimer(target=target)
        (dt, closed), _ = _checked(_action(cell, [_TSYS, obs[i]], _LAW))
        same(evidence, f"dimer/{name}/dTdc", dt, -law[i] / slopes[i], 1e-12, 1e-10)
        same(evidence, f"dimer/{name}/closure", closed, 0.0, 1e-12 * scale * center[1].feed_total, 1e-10)
        (pair,), _ = _checked(_action(cell, [_TSYS], _LAW, _EPS))

        def shifted(delta: float) -> tuple[float, float]:
            (v,), err = _checked(_action(_dimer(epsilon=delta, target=target), [_TSYS], _LAW))
            return v, err

        _refine(evidence, f"dimer/{name}/dc-epsilon", pair, steps,
                [(shifted(h), shifted(-h)) for h in steps], abs(dt))


@pytest.mark.parametrize("fixed", [None, P0])
def test_mixed_transfer_and_third_caloric_actions(fixed: float | None, evidence: Any) -> None:
    from itertools import permutations
    from epcsaft import ParameterActionDirection, PressureActionDirection

    center = _dimer(fixed=fixed)
    label = "system" if fixed is None else "fixed"
    obs = [_HSYS, LN_A, SolvedStateObservable(Kind.PhaseLogActivity, 0, 1),
           *(SolvedStateObservable(Kind.PhaseComponentAmount, 0, j) for j in range(2)),
           SolvedStateObservable(Kind.PhasePressure)]
    pressure, _ = _checked(_action(center, obs, _PRESS))
    v = 1 / center[0].state(T0, P=P0, x=[1, 0], phase="liquid").molar_density
    expected = -v * 1e5 / (R * T0) if fixed is None else 0.0
    same(evidence, f"dimer/{label}/C-P", pressure[2] - 2 * pressure[1], expected, 1e-12, 1e-10)
    same(evidence, f"dimer/{label}/phase-P", pressure[5], 1e5, 1e-7, 1e-10)
    for axis, name in ((_TEMP, "T"), (_PRESS, "P")):
        direction = [axis, _KIJ, _EPS]
        third = _action(center, obs + [CP], *direction)
        cp = third.results[-1]
        assert cp.value is not None
        fixed_pressure_motion = axis is _PRESS and fixed is not None
        if fixed_pressure_motion:
            assert cp.status == Status.Available and cp.action is not None
        else:
            assert cp.status == Status.EnergyOrderUnavailable and cp.action is None
            assert "fifth-order" in cp.diagnostic_message
        exact, _ = _checked(_action(center, obs, *direction))
        assert third.results[0].action == exact[0]
        for j, perm in enumerate(list(permutations(direction))[1:]):
            (other,), _ = _checked(_action(center, [_HSYS], *perm))
            same(evidence, f"dimer/{label}/{name}/permutation-{j}", other, exact[0], 1e-12, 1e-10)
        # At x*=(1,0) the mixed EOS partial of ln(P/RT) vanishes. Rebuild C from
        # pressure-closed component log fugacities independently of the reaction rows.
        force = 0.0
        if axis is _TEMP or fixed is None:
            chart = [PressureActionDirection(axis.temperature_k, axis.pressure_pa, [0, 0])]
            for family, slots in ((ParameterFamily.Kij, [1, 2]), (ParameterFamily.DispersionEnergyOverK, [0])):
                chart.append(PressureActionDirection(composition=[0, 0], parameter=[ParameterActionDirection(family, slots, 1)]))
            phi = center[0].pressure_actions(T0, P0, x=[1, 0], phase="liquid",
                                             observables=[Property.LogFugacityCoefficient], directions=chart)
            force = phi.results[1].action - 2 * phi.results[0].action
        for row, value, scale in (("chemical", exact[2] - 2 * exact[1] - force, 1.0),
                                  ("balance", exact[3] + 2 * exact[4], center[1].feed_total),
                                  ("pressure", exact[5], P0)):
            same(evidence, f"dimer/{label}/{name}/{row}", value, 0.0, 1e-12 * scale, 1e-10)

        def pair_at(h: float, observable: SolvedStateObservable) -> tuple[float, float]:
            case = _dimer(T0 + h * axis.temperature_k, P0 + h * axis.pressure_pa, fixed)
            (pair,), error = _checked(_action(case, [observable], _KIJ, _EPS))
            return pair, error

        steps = [0.5, 0.25, 0.125]
        _refine(evidence, f"dimer/{label}/{name}/D12H", exact[0], steps,
                [(pair_at(h, _HSYS), pair_at(-h, _HSYS)) for h in steps], R * T0 * center[1].feed_total)
        if fixed_pressure_motion:
            assert cp.action is not None
            _refine(evidence, f"dimer/{label}/{name}/D12Cp", cp.action, steps,
                    [(pair_at(h, CP), pair_at(-h, CP)) for h in steps], R)
    unsupported = _action(center, [_HSYS, _TSYS], _KIJ, _EPS, _EPS)
    h, t = unsupported.results
    assert h.value is not None and h.status == Status.ReferenceUnavailable and "third" in h.diagnostic_message
    assert t.action == 0.0 and t.status == Status.Available


@pytest.mark.parametrize("target,quantity", [("enthalpy_j", _HSYS), ("entropy_j_per_k", _SSYS)])
def test_anchored_free_temperature_third_actions(evidence: Any, target: str, quantity: SolvedStateObservable) -> None:
    # A free T consumes g_TTij even when the driven third axis is pressure.
    goal = target, _action(_dimer(), [quantity], _TEMP).results[0].value
    center = _dimer(target=goal)
    steps = [0.5, 0.25, 0.125]
    near = [_dimer(pressure=P0 + sign * h * _PRESS.pressure_pa, target=goal) for h in steps for sign in (1, -1)]
    for label, lower in (("ij", [_KIJ, _EPS]), ("Pi", [_PRESS, _EPS]), ("PP", [_PRESS, _PRESS])):
        batch = _action(center, [_TSYS, quantity], *lower, _PRESS)
        (exact, closure), _ = _checked(batch)
        scale = center[1].feed_total * R * (T0 if target == "enthalpy_j" else 1.0)
        same(evidence, f"dimer/{target}/P-{label}/closure", closure, 0.0, 1e-12 * scale, 1e-10)
        points = [(u[0], error) for u, error in (_checked(_action(case, [_TSYS], *lower)) for case in near)]
        _refine(evidence, f"dimer/{target}/P-{label}/T", exact, steps, list(zip(points[::2], points[1::2])), abs(exact))


def test_reactive_vl_outlet_actions(evidence: Any) -> None:
    """Re-solve the MEA split and read each N h independently on its declared caloric basis."""
    from epcsaft import CaloricBasis, CaloricQuantity, equilibrium as eq
    from tests.equilibrium.test_asl_equilibrium_record import C, R_Q0, reference_mea

    model, target = reference_mea()
    center = solve_equilibrium(model, target(R_Q0))
    compiled = compile_problem(model, target(R_Q0))
    assert center.success and center.mole_fractions[1] > center.mole_fractions[C + 1]
    thermal = Direction(1., 0., [0.] * C, [])
    outlet = [SolvedStateObservable(Kind.PhaseEnthalpy, i) for i in range(2)]
    molar = [SolvedStateObservable(Kind.PhaseProperty, i, 0, Property.TotalEnthalpy) for i in range(2)]
    amounts = [SolvedStateObservable(Kind.PhaseAmount, i) for i in range(2)]
    for i, name in enumerate(("L", "V")):
        value = eq.derivative(model, center, ("PhaseEnthalpy", name), thermal)
        assert value.unit == "J" and value.status == Status.Available
        molar_h = center.phase_caloric(compiled, i, CaloricQuantity.Enthalpy, CaloricBasis.Declared)
        same(evidence, "outlet/MEA/" + name, value.value, center.amounts[i] * molar_h, atol=0., rtol=1e-10)
    for of in ("PhaseEnthalpy", ("PhaseEnthalpy", "L", 0)):
        with pytest.raises(ValueError, match="ordinal|selector"):
            eq.derivative(model, center, of, thermal)
    for j, step in enumerate((0.005, 5., 0.00002)):
        d = Direction(float(j == 0), float(j == 1), [float(j == 2)] + [0.] * (C-1), [])
        first = solved_state_actions(compiled, center, SolvedStateActionRequest(outlet, [d])).results
        mixed = solved_state_actions(compiled, center, SolvedStateActionRequest(outlet, [thermal, d])).results
        samples = []
        for sign in (1, -1, 2, -2):
            q = list(R_Q0)
            q[j] += sign * step
            system = compile_problem(model, target(q))
            result = system.solve()
            assert result.success and result.mole_fractions[1] > result.mole_fractions[C + 1]
            rows = solved_state_actions(system, result, SolvedStateActionRequest(molar + amounts, [thermal])).results
            assert all(r.status == Status.Available for r in rows)
            sample = []
            for h, n in zip(rows[:2], rows[2:], strict=True):
                assert h.value is not None and n.value is not None and h.action is not None and n.action is not None
                sample.append((n.value * h.value, n.action * h.value + n.value * h.action))
            samples.append(sample)
        for i in range(2):
            for k, item in enumerate((first[i], mixed[i])):
                assert item.status == Status.Available and item.action is not None
                plus, minus, wide_plus, wide_minus = (sample[i][k] for sample in samples)
                # Richardson cancels the cubic term in the change over 2h. Compare on the
                # solved J or J/K scale before division amplifies cancellation.
                correction = ((plus - minus) - (wide_plus - wide_minus) / 2) / 3
                same(evidence, f"outlet/MEA/{i}/column-{j}/order-{k+1}", plus + correction,
                     minus + 2 * step * item.action, atol=0., rtol=1e-10, step=step, correction=correction)
