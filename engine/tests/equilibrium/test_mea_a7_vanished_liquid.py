"""Conserved liquid transfer from the A7 neutral vapor at archived flash inputs."""
import json
import math
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, _core
from epcsaft.equilibrium import (
    Amounts, EquilibriumStart, EquilibriumWorkLimits, Free, NeutralReference, Phase, Pinned, Problem, Reaction,
    SolvedStateActionDirection, SolvedStateActionRequest, SolvedStateActionStatus, SolvedStateObservable,
    SolvedStateObservableKind, compile_problem, solve_equilibrium, solve_equilibrium_starts, solved_state_actions,
)
from tests.native_inputs import MEA, nominally_unloaded_mea

REFERENCE = Path(__file__).resolve().parents[2] / "data" / "reference" / "mea-a7"
DECLARATIONS = json.loads((REFERENCE / "vanished-liquid.json").read_text())
CASES = DECLARATIONS["rows"]
Flash = Callable[[dict[str, Any], str | _core.EquilibriumResult], _core.EquilibriumResult]
EQUILIBRIUM_ROW_RESIDUAL = 1e-10
STATE_EQUIVALENCE_TOLERANCE = 1e-10
TOLERANCES = {t.name: t.value for t in _core.tolerances()}


@pytest.fixture(scope="module")
def a7() -> tuple[Mixture, list[Reaction], NeutralReference]:
    model = Mixture(Parameters.from_json(REFERENCE / "parameters.json"))
    _, reactions, _, _, _ = nominally_unloaded_mea(False)
    correlations = {
        row["reaction_id"]: {c["name"]: c["value"]["magnitude"] for c in row["coefficients"]}
        for row in json.loads((REFERENCE / "parameters.json").read_text())["reaction_correlations"]
    }
    # Use the A7 correlations in the existing reference-temperature and log bases.
    for reaction in reactions:
        law = reaction.correlation
        assert law is not None
        if reaction.name == "R2":
            row = correlations["R2"]
            law.a, law.b, law.c, law.d = (
                row["a"] + row["c"] * math.log(law.reference_temperature), row["b_k"], row["c"], row["d_per_k"])
        elif reaction.name == "R4":
            law.a, law.b = correlations["R4"]["a"], correlations["R4"]["b_k"]
        elif reaction.name == "R5":
            row = correlations["R5"]
            law.a, law.b, law.d = (-math.log(10) * row["b"], -math.log(10) * row["a_k"], -math.log(10) * row["c_per_k"])
        reaction.correlation = law
    reference = NeutralReference(solvent="water", standard_molality_mol_per_kg=1.,
                                 solute_molality_ratios=dict(zip(MEA[:2] + MEA[3:], (1., 1., 5., 2., 1., 1., 1., 1.))))
    return model, reactions, reference


@pytest.fixture(scope="module")
def solve(a7: tuple[Mixture, list[Reaction], NeutralReference]) -> Flash:
    model, reactions, reference = a7

    def flash(case: dict[str, Any], start: str | _core.EquilibriumResult) -> _core.EquilibriumResult:
        T, P, *feed = case["inputs"]
        x, y = DECLARATIONS["anchor_guesses"] if start == "seeded" else ([], [])
        return solve_equilibrium(model, Problem(
            T=T, P=P, feed=Amounts(dict(zip(MEA[:3], feed, strict=True))),
            phases=[Phase("L", kind="liquid", support=MEA, composition_guess=x),
                    Phase("V", kind="vapor", support=MEA[:3], composition_guess=y)],
            reactions=reactions, neutral_reference=reference, topology_declared=True, row_tolerance=EQUILIBRIUM_ROW_RESIDUAL),
            start=None if isinstance(start, str) else start)

    return flash


def a7_flash(T: float, P: float, loading: float) -> dict[str, Any]:
    return {"inputs": (T, P, loading, 1.0, 7.929776437398854)}


@pytest.mark.application
def test_a7_dew_point(a7: tuple[Mixture, list[Reaction], NeutralReference], evidence: Any) -> None:
    model, reactions, reference = a7
    feed = [0.3, 1.0, 7.929776437398854]
    problem = Problem(T=353.15, P=Free(), feed=Amounts(dict(zip(MEA[:3], feed, strict=True))),
        phases=[Phase("L", kind="liquid", support=MEA, amount=Pinned(0.0)),
                Phase("V", kind="vapor", support=MEA[:3])],
        reactions=reactions, neutral_reference=reference, row_tolerance=EQUILIBRIUM_ROW_RESIDUAL)
    compiled = compile_problem(model, problem)
    assert compiled.jacobian_rank == len(compiled.coordinate_labels()) == 20
    # Rounded pressure and liquid composition from the neighboring 0.2-loading dew state.
    start = EquilibriumStart(pressure=8000.0,
        compositions=[[1e-5, 0.510, 0.175, 0.1575, 0.1563, 0.00114, 1e-11, 1e-9, 2e-10], []])
    attempts = solve_equilibrium_starts(model, problem, [start], EquilibriumWorkLimits())
    (result,) = attempts.results
    assert result is not None and result.success and result.requested_tolerance_met
    # The round-8 fixed-pressure map places the neutral vapor at 4.337 kPa and the split at 13.011 kPa.
    assert result.pressure is not None and 4337.0 < result.pressure < 13012.0
    assert result.molar_densities[0] > result.molar_densities[1] > 0.0
    liquid_amount, vapor_amount = result.amounts
    assert liquid_amount == 0.0
    for x, n in zip(result.mole_fractions[9:12], feed, strict=True):
        assert abs(vapor_amount * x - n) <= EQUILIBRIUM_ROW_RESIDUAL * sum(feed)
    charge = math.fsum(x * z for x, z in zip(result.mole_fractions[:9], [0, 0, 0, 1, -1, -1, -2, 1, -1], strict=True))
    assert abs(charge) <= EQUILIBRIUM_ROW_RESIDUAL
    pressure = SolvedStateObservable(SolvedStateObservableKind.Pressure)
    for species, expected in (("carbon-dioxide", SolvedStateActionStatus.Available),
                              ("protonated-monoethanolamine", SolvedStateActionStatus.IonicInsertion)):
        direction = SolvedStateActionDirection(0.0, 0.0, [float(name == species) for name in MEA], [])
        (action,) = solved_state_actions(compiled, result, SolvedStateActionRequest([pressure], [direction])).results
        evidence.observe(f"A7/dew-pressure-action/{species}", status=str(action.status), action_Pa_per_mol=action.action)
        assert action.status == expected
        if expected == SolvedStateActionStatus.Available:
            # Neighboring native dew solves in the #276 review give -2769 Pa/mol to 1 Pa/mol.
            assert action.action == pytest.approx(-2769.0, abs=1.0)
        else:
            assert action.action is None


# Pressures from the issue #306 round-8 map, in Pa, on the 1 mol MEA feed basis.
@pytest.mark.parametrize(("T", "P", "loading", "vanished"), [
    (313.15, 6617.360703385514, 0.2, 1),  # only PR guard for 335a67d0 restoration after an unclassified retry
    pytest.param(333.15, 53097.256911496384, 0.2, 1, marks=pytest.mark.application),
    pytest.param(353.15, 43805.10503001105, 0.3, 1, marks=pytest.mark.application),
    pytest.param(333.15, 1769.9085637165463, 0.2, 0, marks=pytest.mark.application),
    pytest.param(393.15, 17550.205504126272, 0.1, 0, marks=pytest.mark.application),
])
def test_a7_phase_disappearance(T: float, P: float, loading: float, vanished: int, solve: Flash, evidence: Any) -> None:
    case = a7_flash(T, P, loading)
    result = solve(case, "cold")
    report = result.vanished_phase_stability
    evidence.observe(f"A7/{T}/{P}", topology=str(result.topology_event), vanished=result.topology_phase,
                     residual=result.convergence.residual,
                     phases=report.present_phases if report else [], work=report.work if report else {},
                     trials=[t.quantities for t in report.trials] if report else [])
    assert not result.success and not result.amounts
    assert result.topology_event == _core.TopologyEvent.PhaseDisappeared and result.topology_phase == vanished
    assert report is not None and report.completed and report.no_descent_in_trial_set
    (survivor,) = report.present_phases
    assert survivor["volume_m3_per_mol"] > 0 and abs(survivor["pressure_row"]) <= EQUILIBRIUM_ROW_RESIDUAL
    if vanished == 0:
        closed_vapor(report, case)
    scored = [t.quantities for t in report.trials if t.evidence != "returned_to_parent"]
    assert scored
    assert all(q["tpd_over_rt"] > q.get("descent_error_estimate_over_rt", 0.0) for q in scored)


@pytest.mark.application
@pytest.mark.parametrize(("T", "P", "start_P", "liquid_mol"), [
    (393.15, 65526.81171601749, None, 0.1174),
    (353.15, 8381.817631074895, 25145.45289322468, 0.2652),
])
def test_a7_liquid_split_after_disappearance(
    T: float, P: float, start_P: float | None, liquid_mol: float, solve: Flash, evidence: Any,
) -> None:
    case = a7_flash(T, P, 0.5)
    start = "cold" if start_P is None else solve(a7_flash(T, start_P, 0.5), "cold")
    result = solve(case, start)
    report = result.vanished_phase_stability
    evidence.observe(f"A7/{T}/{P}", amounts_mol=result.amounts, residual=result.convergence.residual,
                     trials=[t.quantities for t in report.trials] if report else [])
    assert result.success and result.phase_count == 2 and result.requested_tolerance_met
    assert result.amounts[0] == pytest.approx(liquid_mol, abs=0.00005, rel=0)
    if report is None:
        assert start_P is None
        return
    closed_vapor(report, case)
    (endpoint,) = [t.quantities for t in report.trials if "restart_delta_g_over_rt_mol" in t.quantities]
    error = endpoint["restart_error_over_rt_mol"]
    assert endpoint["restart_delta_g_over_rt_mol"] < -error
    if start_P is not None:
        cold = solve(case, "cold")
        assert cold.success and cold.phase_count == 2 and cold.requested_tolerance_met
        assert cold.amounts[0] == pytest.approx(liquid_mol, abs=0.00005, rel=0)
        assert result.objective == pytest.approx(cold.objective, abs=error, rel=0)


@pytest.mark.application
def test_a7_seeded_optimizer_error(solve: Flash, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    start = solve(a7_flash(353.15, 25145.45289322468, 0.5), "cold")
    options = tmp_path / "ipopt.opt"
    options.write_text("diverging_iterates_tol 0.1\n")
    monkeypatch.setenv("EPCSAFT_IPOPT_OPTIONS_FILE", str(options))
    result = solve({"inputs": (353.15, 8381.817631074895, 5e7, 1e8, 7.929776437398854e8)}, start)
    assert result.solver_status == "DIVERGING_ITERATES" and result.topology_phase == 0
    assert not result.success and result.vanished_phase_stability is None


def closed_vapor(report: _core.StabilityReport, case: dict[str, Any]) -> dict[str, float]:
    (vapor,) = report.present_phases
    assert vapor["volume_m3_per_mol"] > 0.0
    assert vapor["amount_mol"] == pytest.approx(sum(case["inputs"][2:]), rel=EQUILIBRIUM_ROW_RESIDUAL)
    assert abs(vapor["pressure_row"]) <= EQUILIBRIUM_ROW_RESIDUAL
    assert abs(vapor["charge_residual"]) <= TOLERANCES["COMPOSITION_SUM_TOLERANCE"]
    assert vapor["reservoir_inventory_error_mol"] <= TOLERANCES["ADDITION_MATERIAL_BALANCE"] * vapor["amount_mol"]
    assert vapor["reservoir_plane_residual_over_rt"] <= EQUILIBRIUM_ROW_RESIDUAL
    return vapor


def liquid_trials(report: _core.StabilityReport) -> list[_core.StabilityTrial]:
    return [
        trial for trial in report.trials if trial.quantities.get("liquid_root_residual", math.inf)
        <= TOLERANCES["DENSITY_ROOT_RESIDUAL"] and trial.quantities["liquid_root_log_displacement"]
        <= TOLERANCES["DENSITY_ANCHOR_LOG_WINDOW"]
    ]


@pytest.mark.application
@pytest.mark.parametrize("row", [row for row, case in CASES.items() if "split" in case])
def test_a7_vanished_liquid_split(row: str, solve: Flash, evidence: Any) -> None:
    case = CASES[row]
    reference = case["split"]
    states = {start: solve(case, start) for start in ("cold", "seeded")}
    for start, result in states.items():
        assert result.success and result.requested_tolerance_met, (row, start, result.message)
        assert result.convergence.residual <= EQUILIBRIUM_ROW_RESIDUAL
    (losing_start,) = case["vanished"]
    recovered = states[losing_start]
    sibling = states["seeded" if losing_start == "cold" else "cold"]
    for name, actual, independent in (
        ("amounts_mol", recovered.amounts, sibling.amounts),
        ("densities_mol_m3", recovered.molar_densities, sibling.molar_densities),
        ("x", recovered.mole_fractions, sibling.mole_fractions),
    ):
        assert actual == pytest.approx(independent, rel=STATE_EQUIVALENCE_TOLERANCE, abs=STATE_EQUIVALENCE_TOLERANCE)
        assert independent == pytest.approx(reference[name], rel=STATE_EQUIVALENCE_TOLERANCE, abs=STATE_EQUIVALENCE_TOLERANCE)
    report = recovered.vanished_phase_stability
    assert report is not None
    vapor = closed_vapor(report, case)
    (witness,) = [t for t in liquid_trials(report) if "restart_liquid_tpd_over_rt" in t.quantities]
    assert witness.resolved_descent and report.descent == "resolved_descent"
    q = witness.quantities
    transfer = witness.split_checks[-1]
    assert transfer["beta_mol"] > 0 and transfer["admitted"] == 1
    assert "component_error_mol" not in transfer
    assert transfer["moiety_error_mol"] <= TOLERANCES["ADDITION_MATERIAL_BALANCE"] * vapor["amount_mol"]
    assert transfer["delta_g_over_rt"] < -transfer["error_estimate_over_rt"]
    assert q["restart_residual"] <= EQUILIBRIUM_ROW_RESIDUAL
    assert q["restart_liquid_amount_mol"] == recovered.amounts[0]
    error = q["restart_error_over_rt_mol"]
    assert q["restart_delta_g_over_rt_mol"] < -error
    assert q["restart_delta_g_over_rt_mol"] == pytest.approx(reference["delta_g_over_rt_mol"], abs=error, rel=0)
    assert recovered.objective == pytest.approx(sibling.objective, abs=error, rel=0)

    # The native reservoir plane is evaluated directly at the admitted liquid, without
    # another trial optimization. The retained secants use the sibling liquid composition.
    plane = q["restart_liquid_tpd_over_rt"]
    fine, coarse = reference["secants_over_rt"]
    discrepancy = abs(fine - coarse)
    # Use the retained finite-transfer energy uncertainty for the two much
    # smaller additions and convert each extensive error to a secant error.
    secant_error = transfer["error_estimate_over_rt"] * (1.0 / 1e-5 + 1.0 / 1e-4)
    allowance = discrepancy + q["descent_error_estimate_over_rt"] + secant_error
    assert plane < 0
    assert abs(plane - fine) <= allowance and abs(plane - coarse) <= allowance
    assert abs(plane - fine) < abs(plane - coarse)
    evidence.observe(f"A7/{row}", recover_from=losing_start, amounts_mol=recovered.amounts,
                     residual=recovered.convergence.residual, plane=plane, secants=[fine, coarse],
                     plane_allowance=allowance, transfer=transfer, restart=q, work=report.work)


@pytest.mark.application
@pytest.mark.parametrize(("row", "start"), [
    (row, start)
    for row, case in CASES.items() if "split" not in case for start in case["vanished"]
])
def test_a7_vanished_liquid_trials(row: str, start: str, solve: Flash, evidence: Any) -> None:
    case = CASES[row]
    result = solve(case, start)
    report = result.vanished_phase_stability
    assert report is not None
    vapor = closed_vapor(report, case)
    trials = report.trials
    evidence.observe(f"A7/{row}/{start}", vapor=vapor, outcome=report.descent, work=report.work,
                     trials=[{"seed": t.seed, "outcome": t.evidence, "message": t.message,
                              "composition": t.composition, "quantities": t.quantities, "transfers": t.split_checks}
                             for t in trials])
    assert not result.success and not result.amounts
    assert result.topology_event == _core.TopologyEvent.PhaseDisappeared and result.topology_phase == 0
    assert report.completed and report.work["trial_invocations"] > 0
    assert report.descent == "no_witness" and report.no_descent_in_trial_set and not report.undecided
    fixed = {"positive-neutral-base", "near-pure-0", "near-pure-1", "near-pure-2"} | ({"declared-liquid"} if start == "seeded" else set())
    # The retry path, which differs by linear solver, may also supply the removed phase and the physical-mol liquid.
    seeds = [trial.seed for trial in trials]
    assert fixed <= set(seeds) <= fixed | {"removed-phase", "physical-mol-liquid"} and len(seeds) == len(set(seeds))
    admitted = liquid_trials(report)
    returned = [t for t in trials if t.evidence == "returned_to_parent"]
    assert admitted and len(admitted) + len(returned) == len(trials)
    assert all(t.evidence == "returned_to_parent" for t in trials if t.seed == "near-pure-0")
    assert all(list(t.phase.support) == list(range(len(MEA))) and t.optimizer.success for t in trials)
    for trial in admitted:
        assert trial.evidence == "no_resolved_descent"
        q = trial.quantities
        assert q["tpd_over_rt"] > q["descent_error_estimate_over_rt"] >= 0.0, trial.seed
    parent_x = [n / vapor["amount_mol"] for n in case["inputs"][2:]] + [0.0] * (len(MEA) - 3)
    coincidence = TOLERANCES["PHASE_COINCIDENCE_DISTANCE"]
    for trial in returned:
        assert max(abs(w - x) for w, x in zip(trial.composition, parent_x, strict=True)) <= coincidence
        assert abs(math.log(trial.quantities["volume_m3_per_mol"] / vapor["volume_m3_per_mol"])) <= coincidence
        assert not trial.split_checks
