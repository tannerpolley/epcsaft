"""Installed-wheel transport of critical and envelope declarations, against independent teqp and FeOs values."""
import csv
import math
from pathlib import Path
from typing import Any

import pytest
from epcsaft import DensityDiagnosticRequest, Mixture, Parameters, Pure, _core, tolerances, trace
from epcsaft.equilibrium import (Amounts, critical_point, CriticalDeclaration, EnvelopeCondition, EnvelopeCoordinate, Free, Phase, Pinned,
                                 Problem, compile_problem, solve_equilibrium)
from tests.native_inputs import parameters, same
from tests.packets import parameters_json


def test_critical_candidate_matches_teqp() -> None:
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",)))
    declaration = CriticalDeclaration()
    declaration.density_guess_mol_per_m3 = 5000.0
    problem = Problem(T=Free(375.0), P=Free(1.0e6), feed=Amounts({"propane": 1.0}), phases=[Phase("F", kind="liquid")],
                      row_tolerance=1e-11, critical=declaration)
    result = solve_equilibrium(model, problem)
    assert result.success, result.message
    # teqp v0.23.2 solve_pure_critical on the same packet (analysis issue-224-sliceB critical-pure.csv).
    assert result.temperature == pytest.approx(375.14002748147936, rel=1e-8), result.message
    assert result.critical is not None and abs(result.critical.eigenvalues[0]) <= result.critical.zero_band
    compiled = compile_problem(model, problem)
    assert result.identified_phase_states(compiled) == [_core.DensityBranch.Unspecified]
    candidate = critical_point(model, T_guess=375.0, P_guess=1.0e6, rho_guess=5000.0)
    assert candidate.temperature == pytest.approx(result.temperature, rel=1e-8), candidate.message
    assert candidate.critical is not None and abs(candidate.critical.eigenvalues[0]) <= candidate.critical.zero_band


def test_density_pathology_report_finds_and_distinguishes_eicosane_critical_candidates() -> None:
    model = Pure(parameters(((282.553, 7.9849, 3.9869, 257.75),)))
    temperatures, P = [170, 180, 183, 780, 790], 139e6
    report = model.density_pathology_report(temperatures, P)
    assert report.probe_pressure_pa == P and [c.temperature_k for c in report.isotherms] == temperatures
    assert report.additional_dense_loop and report.multiple_critical_points and not report.partial
    assert [pair.kind for pair in report.isotherms[0].loop_pairs] == ["primary", "secondary"]
    assert [c.temperature_bracket_k for c in report.critical_candidates] == [[180.0, 183.0], [780.0, 790.0]]
    for candidate, (t, p, rho) in zip(report.critical_candidates, [
        (181.498966, 400834293, 4353.747834), (785.027938, 1466924.74, 770.456006),
    ], strict=True):
        r = candidate.result
        assert candidate.confirmed and r is not None and r.requested_tolerance_met
        assert max(map(abs, r.classified_residuals)) <= 1e-10
        assert r.temperature == pytest.approx(t, rel=0, abs=5e-6)
        assert r.pressure == pytest.approx(p, rel=0, abs=0.5)
        assert r.molar_densities == pytest.approx([rho], rel=0, abs=0.0005)
        assert r.critical is not None and abs(r.critical.eigenvalues[0]) <= r.critical.zero_band
        estimate = r.numerical_estimates
        assert estimate is not None and estimate.temperature.resolved and estimate.densities[0].resolved
    first, second = (c.result for c in report.critical_candidates)
    assert first is not None and second is not None
    a, b = first.numerical_estimates, second.numerical_estimates
    assert a is not None and b is not None and first.temperature is not None and second.temperature is not None
    assert first.temperature + a.temperature.absolute < second.temperature - b.temperature.absolute
    assert second.molar_densities[0] + b.densities[0].absolute < first.molar_densities[0] - a.densities[0].absolute

    request = DensityDiagnosticRequest()
    request.nodes = [s.molar_density for s in report.isotherms[0].diagnostics.samples if s.declared]
    declared = model.density_pathology_report([170, 180], P, density_request=request)
    for cut in declared.isotherms:
        direct = model.density_diagnostics(cut.temperature_k, P, nodes=request.nodes)
        assert cut.diagnostics.declared_crossings == direct.declared_crossings
        for calculated, expected in ((cut.diagnostics.pressure_roots, direct.pressure_roots),
                                     (cut.diagnostics.spinodals, direct.spinodals)):
            assert [(r.mechanical_sign, r.lower, r.upper, r.residual, r.physical_branch) for r in calculated] == [
                (r.mechanical_sign, r.lower, r.upper, r.residual, r.physical_branch) for r in expected]

    retained = model.density_pathology_report(temperatures, P, critical_limits=_core.EquilibriumWorkLimits(attempts=1))
    assert retained.partial and retained.additional_dense_loop and not retained.multiple_critical_points
    assert retained.critical_candidates[0].confirmed and "budget exhausted" in retained.critical_candidates[1].cause
    # The wide temperature bracket gives a negative mean fold pressure. Its
    # positive fallback start makes the compiled rows numerically rank deficient.
    failed = model.density_pathology_report([170, 790], 1e300)
    refused, = failed.critical_candidates
    assert failed.partial and failed.additional_dense_loop and not failed.multiple_critical_points
    assert refused.result is not None and not refused.result.success and not refused.confirmed
    assert "rank-deficient" in refused.cause
    request.max_evaluations = 2
    incomplete = model.density_pathology_report(temperatures, P, density_request=request)
    assert incomplete.partial and not incomplete.critical_candidates
    assert all(c.diagnostics.evaluations == 2 and "budget exhausted" in c.diagnostics.stop for c in incomplete.isotherms)


def test_density_pathology_report_propane_only_has_one_critical_candidate() -> None:
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",)))
    report = model.density_pathology_report([370, 380], 1e6)
    assert not report.additional_dense_loop and not report.multiple_critical_points and not report.partial
    candidate, = report.critical_candidates
    assert candidate.confirmed and candidate.result is not None
    assert candidate.result.temperature == pytest.approx(375.14002748147936, rel=1e-8)


def test_associating_critical_candidate_after_failed_declared_start() -> None:
    # Retained numerical baseline: the same packet's critical equations solved from a declared 4*epsilon/k seed.
    model = Pure(Parameters.from_json(parameters_json("ascani-2022-case-study-2-electrolyte-lle", 3), components=("water",)))
    declaration = CriticalDeclaration()
    declaration.density_guess_mol_per_m3 = 9960.986137627624
    problem = Problem(T=Free(503.19124775), P=Free(1e6), feed=Amounts({"water": 1.0}),
                      phases=[Phase("F", kind="liquid")], critical=declaration)
    result = solve_equilibrium(model, problem)
    assert result.success, result.message
    assert result.temperature == pytest.approx(699.9801552748312, rel=1e-10)
    assert result.pressure == pytest.approx(38835718.7905412, rel=1e-10)
    assert result.critical is not None and result.critical.rank == result.unknown_count
    assert abs(result.critical.eigenvalues[0]) <= result.critical.zero_band
    assert max(map(abs, result.classified_residuals)) <= 1e-10
    search = result.critical_search
    assert search is not None and search.selected is not None
    cap = {t.name: t.value for t in tolerances()}
    assert all(i <= cap["EQUILIBRIUM_RECOVERY_WORK"] and e <= cap["EQUILIBRIUM_RECOVERY_EVALUATIONS"]
               and h <= cap["EQUILIBRIUM_RECOVERY_HESSIAN_CALLS"] for i, e, h in search.added_work)
    assert all(r.numerical_estimates is not None and r.numerical_estimates.cause == ""
               for r in search.results if r.success)


def test_envelope_condition_matches_feos_bubble() -> None:
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    condition = EnvelopeCondition()
    condition.kind, condition.target = EnvelopeCoordinate.LogTemperature, math.log(180.0)
    problem = Problem(T=Free(180.0), P=Free(1.0e5), feed=Amounts({"methane": 0.5, "ethane": 0.5}), row_tolerance=1e-11,
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))], envelope=condition)
    result = solve_equilibrium(model, problem)
    # FeOs v0.10.1 bubble_point at 180 K (analysis issue-224-sliceB envelope-points.csv).
    assert result.pressure == pytest.approx(1596859.111206796, rel=1e-7), result.message


def test_azeotrope_declaration_reaches_the_native_rows() -> None:
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    phases = [Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))]
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    rows = [row.eqid for row in compile_problem(model, Problem(T=200.0, P=Free(), feed=feed, phases=phases, azeotrope=True)).rows]
    # One total-amount balance and one equal-composition row replace the two species balances of the bubble cell.
    assert rows.count("material_balance") == 1 and rows[-1] == "azeotrope_condition", rows
    with pytest.raises(ValueError, match="azeotrope cell requires"):
        compile_problem(model, Problem(T=Free(200.0), P=Free(), feed=feed, phases=phases, azeotrope=True))


@pytest.mark.parametrize("temperature", [375.13, 375.139])
def test_propane_two_density_reference(temperature: float) -> None:
    source = Path(__file__).resolve().parents[3] / "packaging/conda-forge/qualification/binary128-roots.csv"
    with source.open(encoding="utf-8") as stream:
        roots = next(row for row in csv.DictReader(stream)
                     if row["method"] == "binary128" and float(row["T_K"]) == temperature)
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",)))
    problem = Problem(T=temperature, P=Free(), row_tolerance=1e-12, feed=Amounts({"propane": 1}),
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0))])
    with trace(diagnostics=True):
        result = solve_equilibrium(model, problem)
    assert result.success and result.requested_tolerance_met, result.message
    estimates = result.numerical_estimates
    assert estimates is not None
    for i, name in enumerate(("rho_L", "rho_V")):
        error = abs(math.log(result.molar_densities[i] / float(roots[name])))
        assert error <= 1e-10 and error <= estimates.densities[i].chart
    diagnostics = result.linear_solve_diagnostics
    assert diagnostics is not None and diagnostics.system == "one_component_two_density_reduction"
    assert diagnostics.precision_bits == 64 and diagnostics.point_kind == "endpoint"
    rank = result.last_rank
    assert rank is not None and diagnostics.forward_error_estimate == rank.observation.error
    assert 0 < diagnostics.forward_error_estimate <= 1e-10


@pytest.mark.parametrize("temperature", [300.0, 375.139])
def test_saturation_conditioning_transport(temperature: float) -> None:
    """A retained double warning remains distinct from the returned wider estimate through Python."""
    model = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",)))
    problem = Problem(T=temperature, P=Free(1e5), feed=Amounts({"propane": 1}),
                      phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0))])
    result = solve_equilibrium(model, problem)
    assert result.success, result.message
    record = next(r for r in result.rank_records if r.basis == "log_density")
    assert record.observation.point_kind == "endpoint"
    warning = record.first_conditioning_warning
    if temperature == 300:
        assert warning is None
    else:
        assert warning is not None
        assert warning.precision_bits == 53 and warning.error >= 9.5e-9
        assert warning.point_kind == "last_linearization" and len(warning.coordinates) == 2
        assert warning.controls[0] == temperature
        assert record.observation.precision_bits > 53
        assert record.observation.error < warning.criterion_value


def test_polish_endpoint_conditioning() -> None:
    import importlib.util
    import sys
    from pathlib import Path

    path = Path(__file__).resolve().parents[3] / "engine/tests/cases/tpd-phase-discovery/scripts/baseline.py"
    spec = importlib.util.spec_from_file_location("conditioning_baseline", path)
    assert spec is not None and spec.loader is not None
    baseline = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = baseline
    spec.loader.exec_module(baseline)
    from epcsaft import equilibrium as eq
    expected = {"case-1/two-liquid", "case-6/figure-2-point-7"}
    seen: set[str] = set()
    for name, model, problem in baseline.declared_cases():
        if name not in expected:
            continue
        # The top-level electrolyte two-liquid route ends on an exact Newton step with no factor at the returned point
        # and adds none (ALG-TERMINATION); the ordinary driver's polish, a compiled solve(), publishes its endpoint factor.
        ordinary = name == "case-6/figure-2-point-7"
        result = eq.compile_problem(model, problem).solve() if ordinary else eq.solve_equilibrium(model, problem)
        assert result.success
        observation = next(rank.observation for rank in result.rank_records if rank.basis == "numerical")
        print(name, "available", observation.available, "condition", observation.condition,
              "point", observation.point_kind, "cause", observation.cause, "error", observation.error)
        if ordinary:
            assert observation.available and observation.condition > 0
            assert observation.point_kind == "endpoint"
            assert observation.cause == "inner_floor_unavailable"
        else:
            assert not observation.available
            assert observation.point_kind == "last_linearization"
        seen.add(name)
        if seen == expected:
            break
    assert seen == expected


def test_diffusive_spinodal_transport(evidence: Any) -> None:
    from epcsaft.equilibrium import SpinodalDeclaration

    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    declaration = SpinodalDeclaration()
    declaration.density_guess_mol_per_m3 = 4000.0
    declaration.density_nodes = [100.0 * 200.0 ** (k / 80) for k in range(81)]
    result = solve_equilibrium(model, Problem(T=250.0, P=Free(1e6), feed=Amounts({"methane": 0.5, "ethane": 0.5}),
        phases=[Phase("F", kind="liquid")], spinodal=declaration, row_tolerance=1e-11))
    assert result.success and result.spinodal is not None, result.message
    assert result.critical is None
    same(evidence, "spinodal/1/0/rho", result.molar_densities[0])
    assert len(result.spinodal.search.brackets) == 2
    assert result.spinodal.normalized_null_residual <= 1e-10
    assert [r.eqid for r in result.rows].count("diffusive_spinodal") == 3
