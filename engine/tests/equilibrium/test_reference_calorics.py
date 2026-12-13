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
