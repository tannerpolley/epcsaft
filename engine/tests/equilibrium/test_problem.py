import gc
import math
import struct
from collections.abc import Sequence
from pathlib import Path

import pytest

from epcsaft import DeclarationError, Mixture, ParameterError, Parameters, Pure, Stop, _core, equilibrium, regression, tolerances
from epcsaft.equilibrium import (
    Amounts,
    Free,
    Molalities,
    Phase,
    Problem,
    problem_from_mapping,
    solve_equilibrium,
)

from tests.equilibrium.test_declared_starts import _mea_flash
from tests.native_inputs import MEA, aqueous_electrolyte, mea_mapping
from tests.packets import PACKETS, parameters_json


def mixture() -> Mixture:
    return Mixture(Parameters.from_json(
        parameters_json("gross-2001-methane-ethane", 3),
        components=("methane", "ethane"),
    ))


def problem(feed: Amounts, **phase: object) -> Problem:
    return Problem(phases=[Phase("L", kind="liquid", **phase)], T=300.0, P=1.0e5, feed=feed)  # type: ignore[arg-type]


@pytest.mark.parametrize(("packet", "component", "source_T", "target_T"), [
    ("gross-2001-propane/4", "propane", 250.0, 300.0),
    ("gross-2001-methane-ethane/4", "methane", 130.0, 150.0),
    ("feos-gross-sadowski-2002/1", "methanol", 300.0, 325.0),
    ("gross-vrabec-2006/1", "acetone", 300.0, 350.0),
])
def test_compiled_saturation_at_temperature(packet: str, component: str, source_T: float, target_T: float) -> None:
    parameters = Parameters.from_packets(PACKETS, [(packet, [component])])
    pure = Pure(parameters)
    handle = equilibrium.compile_problem(pure, pure.saturation(source_T))
    target = handle.at_temperature(temperature=target_T)
    del pure, handle
    gc.collect()
    result = target.solve_saturation()

    fresh = Pure(parameters)
    expected = solve_equilibrium(fresh, fresh.saturation(target_T))
    assert result.success and expected.success
    assert result.temperature == expected.temperature == target_T
    assert result.pressure is not None and expected.pressure is not None
    assert result.molar_densities[0] > result.molar_densities[1]
    for actual, reference in (([result.pressure], [expected.pressure]),
                              (result.molar_densities, expected.molar_densities),
                              (result.phase_pressures, expected.phase_pressures),
                              (result.amounts, expected.amounts), (result.mole_fractions, expected.mole_fractions),
                              (result.residuals, expected.residuals)):
        assert all(math.isfinite(value) for value in (*actual, *reference))
        assert struct.pack(f"{len(actual)}d", *actual) == struct.pack(f"{len(reference)}d", *reference)


def test_unknown_species_and_amount_status_are_rejected_by_name() -> None:
    model = mixture()
    with pytest.raises(ParameterError, match="unknown species methnae"):
        problem(Amounts({"methnae": 1.0}))._native(model)
    with pytest.raises(ParameterError, match="unknown amount status fixed"):
        problem_from_mapping({
            "phases": [{"name": "L", "kind": "liquid", "amount": {"status": "fixed"}}],
            "T": 300.0,
            "P": 1.0e5,
            "feed": {"basis": "amounts", "values": {"methane": 1.0}},
        })


def test_phase_amount_guess_is_rejected_by_name() -> None:
    model, feed = mixture(), Amounts({"methane": 1.0})
    problem(feed, amount=Free())._native(model)
    with pytest.raises(ParameterError, match=r"phase L.*phase-amount guesses are not supported.*Free\(\)"):
        problem(feed, amount=Free(0.3))._native(model)


def test_named_guess_follows_the_declared_support() -> None:
    # A supported phase's guess has one entry per support component; a name map must start the same solve.
    def solve(first: object, second: object) -> equilibrium.EquilibriumResult:
        return solve_equilibrium(mixture(), Problem(T=200.0, P=2e6, feed=equilibrium.MoleFractions({"methane": 0.5, "ethane": 0.5}),
            phases=[Phase("Le", kind="liquid", support=["ethane"], composition_guess=first),  # type: ignore[arg-type]
                    Phase("Lm", kind="liquid", support=["methane"], composition_guess=second)]))  # type: ignore[arg-type]
    positional, named = solve((1.0,), (1.0,)), solve({"ethane": 1.0}, {"methane": 1.0})
    assert positional.success and named.mole_fractions == positional.mole_fractions
    assert named.molar_densities == positional.molar_densities and named.amounts == positional.amounts


def test_named_guess_follows_native_support_order() -> None:
    # Native sorts a declared support into component order; a name map must not follow the caller's order.
    model = Mixture(Parameters.from_json(
        parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=("water", "isobutanol")))

    def solve(first: object, second: object) -> equilibrium.EquilibriumResult:
        return solve_equilibrium(model, Problem(T=293.15, P=1e5, feed=equilibrium.Amounts({"water": .6, "isobutanol": .4}),
            phases=[Phase("Lw", kind="liquid", support=["isobutanol", "water"], composition_guess=first),  # type: ignore[arg-type]
                    Phase("Lo", kind="liquid", support=["isobutanol", "water"], composition_guess=second)]))  # type: ignore[arg-type]
    positional = solve((.999, .001), (.3, .7))
    named = solve({"isobutanol": .001, "water": .999}, {"isobutanol": .7, "water": .3})
    assert positional.success and named.mole_fractions == positional.mole_fractions and named.amounts == positional.amounts


def test_generic_phase_requires_an_explicit_kind() -> None:
    model = mixture()
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    with pytest.raises(ParameterError, match="phase V requires an explicit kind"):
        Problem(phases=[Phase("V")], T=300.0, P=1.0e5, feed=feed)._native(model)
    named = Problem(phases=[Phase("V", kind="liquid")], T=300.0, P=1.0e5, feed=feed)
    assert named._native(model).phases[0].kind == _core.PhaseKind.Liquid
    # Name-based inference is gone: a phase named V declared liquid solves as the liquid branch.
    result = solve_equilibrium(model, named)
    liquid = solve_equilibrium(model, problem(feed))
    assert result.success and liquid.success
    assert result.molar_densities == liquid.molar_densities


def test_omitted_and_explicit_empty_support_are_distinct() -> None:
    model = mixture()
    feed = Amounts({"methane": 0.5, "ethane": 0.0})
    omitted = problem(feed)._native(model)
    assert omitted.phases[0].support == [] and omitted.phases[0].support_declared is False
    compiled = equilibrium.compile_problem(model, omitted)
    assert compiled.removed_species == [1]
    explicit = problem(feed, support=("methane", "ethane"))._native(model)
    assert explicit.phases[0].support == [0, 1] and explicit.phases[0].support_declared is True
    assert equilibrium.compile_problem(model, explicit).removed_species == [1]
    empty = problem(feed, support=())._native(model)
    assert empty.phases[0].support == [] and empty.phases[0].support_declared is True
    with pytest.raises(ParameterError, match="empty support in phase L"):
        equilibrium.compile_problem(model, empty)


def test_caller_row_tolerance_maps_and_reports_its_outcome() -> None:
    model = mixture()
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    default = solve_equilibrium(model, problem(feed))
    assert default.success and default.convergence.criterion is not None
    assert default.requested_tolerance_met is True
    requested = Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1.0e5, feed=feed, row_tolerance=1.0e-8)
    assert requested._native(model).row_tolerance == 1.0e-8
    result = solve_equilibrium(model, requested)
    criterion = result.convergence.criterion
    del result
    assert criterion is not None
    assert criterion.value == 1.0e-8
    with pytest.raises(ParameterError):
        solve_equilibrium(model, Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1.0e5, feed=feed, row_tolerance=-1.0))

    defaults = {entry.name: entry.value for entry in tolerances()}
    inherited = Mixture(model.parameters, solver_options={"EQUILIBRIUM_ROW_RESIDUAL": 1e-7})
    inherited_result = solve_equilibrium(inherited, problem(feed))
    assert inherited_result.convergence.criterion is not None
    assert inherited_result.convergence.criterion.value == 1e-7
    action = equilibrium.SolvedStateActionRequest(
        [equilibrium.SolvedStateObservable(equilibrium.SolvedStateObservableKind.Pressure)],
        [equilibrium.SolvedStateActionDirection(1.0, 0.0, [0.0, 0.0], [])])
    with pytest.raises(ParameterError, match="central result does not match the compiled system"):
        equilibrium.solved_state_actions(equilibrium.compile_problem(inherited, problem(feed)), default, action)
    for tolerance in (defaults["EQUILIBRIUM_ROW_RESIDUAL"], 1e-8, 1e-12):
        ordinary = Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1e5,
            feed=Amounts({"methane": 50.0, "ethane": 50.0}), row_tolerance=tolerance)
        solved = solve_equilibrium(inherited, ordinary)
        assert solved.convergence.criterion is not None
        assert solved.convergence.criterion.value == tolerance
        inner = tolerance * defaults["EQUILIBRIUM_INNER_TOLERANCE_FACTOR"]
        for name in ("tol", "acceptable_tol", "constr_viol_tol"):
            assert math.isclose(solved.solver_settings[name], inner, rel_tol=1e-15)
        assert math.isclose(solved.solver_settings["dual_inf_tol"], 100.0 * inner, rel_tol=1e-15)
        # The declared-start route always runs Ipopt even on a square bubble cell.
        bubble = Problem(phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=equilibrium.Pinned(0.0))],
            T=180.0, P=Free(1e5), feed=feed, row_tolerance=tolerance)
        starts = equilibrium.solve_equilibrium_starts(inherited, bubble, [equilibrium.EquilibriumStart()], equilibrium.EquilibriumWorkLimits())
        candidate = starts.results[0]
        assert candidate is not None, starts.causes
        for name in ("tol", "acceptable_tol", "constr_viol_tol", "dual_inf_tol"):
            assert math.isclose(candidate.solver_settings[name], tolerance, rel_tol=1e-15)
    for options in ({"unknown": 1.0}, {"CLOSE_PACKING_FRACTION": 0.7}, {"DENSITY_ROOT_RESIDUAL": 0.0},
                    {"DENSITY_ROOT_RESIDUAL": -1.0}, {"DENSITY_ROOT_RESIDUAL": math.inf},
                    {"ASSOCIATION_RESIDUAL": math.nan}, {"ASSOCIATION_RESIDUAL": True},
                    {"ASSOCIATION_RESIDUAL": "bad"}, {"FIT_FUNCTION_TOLERANCE": 1e-8}):
        with pytest.raises(ParameterError, match=next(iter(options))):
            Mixture(model.parameters, solver_options=options)  # type: ignore[arg-type]
    with pytest.raises(ParameterError, match="EQUILIBRIUM_ROW_RESIDUAL"):
        Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1e5, feed=feed, row_tolerance=True)._native(model)
    with pytest.raises(ParameterError, match="FIT_FUNCTION_TOLERANCE"):
        regression.FitControls(maximum_iterations=1, maximum_elapsed_time_seconds=10, function_tolerance=True)
    for tolerance in (math.ulp(0.0), float.fromhex("0x1.fffffffffffffp+1023")):
        with pytest.raises(ParameterError, match="EQUILIBRIUM_ROW_RESIDUAL.*dual_inf_tol"):
            solve_equilibrium(model, Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1e5,
                feed=Amounts({"methane": 50.0, "ethane": 50.0}), row_tolerance=tolerance))
    with pytest.raises(ParameterError, match="duplicate"):
        regression.FitControls(maximum_iterations=1, maximum_elapsed_time_seconds=10,
            function_tolerance=1e-8, solver_options={"FIT_FUNCTION_TOLERANCE": 1e-8})
    mapped = problem_from_mapping({
        "phases": [{"name": "L", "kind": "liquid"}], "T": 300.0, "P": 1.0e5,
        "feed": {"basis": "amounts", "values": {"methane": 1.0}}, "row_tolerance": 1.0e-9,
    })
    assert mapped.row_tolerance == 1.0e-9


def test_all_pinned_rank_deficient_declaration_is_not_run() -> None:
    model = mixture()
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    pinned = Problem(
        phases=[Phase("L", kind="liquid", amount=equilibrium.Pinned(1.0))], T=Free(300.0), P=1.0e5, feed=feed
    )
    result = solve_equilibrium(model, pinned)
    assert not result.success
    assert result.generic_nullity > 0 and result.unknown_count == result.jacobian_rank + result.generic_nullity
    assert result.residuals == [] and math.isnan(result.convergence.residual)
    assert result.requested_tolerance_met is None


def test_malformed_explicit_mapping_fields_are_rejected() -> None:
    def mapped(**changes: object) -> Problem:
        return problem_from_mapping({"phases": [{"name": "L", "kind": "liquid"}], "T": 300.0, "P": 1.0e5,
                                     "feed": {"basis": "amounts", "values": {"methane": 1.0}}, **changes})
    # Omissions and defaults keep their meaning: a free amount, declared topology, a fixed mapped value.
    default = mapped()
    assert isinstance(default.phases, tuple) and isinstance(default.phases[0].amount, Free)
    assert default.topology_declared is True and mapped(T={"value": 310.0}).T == 310.0
    # Each malformed field used to become a free phase, a zero amount, T = 0 K or declared topology.
    for changes in (
        {"phases": [{"name": "L", "kind": "liquid", "amount": 1.0}]},
        {"phases": [{"name": "L", "kind": "liquid", "amount": {"status": "pinned"}}]},
        {"T": {"free": False}},
        {"topology_declared": "false"},
    ):
        with pytest.raises(ParameterError):
            mapped(**changes)


def test_incidental_ipopt_options_preserve_equilibrium_state(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("EPCSAFT_IPOPT_OPTIONS_FILE", raising=False)
    monkeypatch.chdir(tmp_path)
    model = Mixture(Parameters.from_mapping(mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 3)), components=MEA))
    declaration = _mea_flash(5918.5286, Phase("V", kind="vapor", support=MEA[:3]))
    clean = solve_equilibrium(model, declaration)
    (tmp_path / "ipopt.opt").write_text("mu_strategy adaptive\nmax_iter 0\nbogus_option 1\n")
    stray = solve_equilibrium(model, declaration)
    assert clean.success and stray.success
    for key in ("amounts", "mole_fractions", "molar_densities"):
        assert all(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-12)
                   for x, y in zip(getattr(stray, key), getattr(clean, key), strict=True))


def test_ipopt_initialization_or_fatal_return_publishes_no_state(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # An explicitly selected options file with an unknown option fails Initialize(); a linear solver Ipopt
    # never has (`custom` needs an application-supplied solver, which the Engine never passes) fails
    # OptimizeTNLP() before any iterate, leaving the fallback start, whose classified
    # rows (1.50) meet this deliberately loose criterion. A zero iteration budget is an eligible
    # non-error stop: its polished start meets the rows and still publishes.
    model = mixture()
    loose = Problem(phases=[Phase("L", kind="liquid")], T=300.0, P=1.0e5,
                    feed=Amounts({"methane": 0.5, "ethane": 0.5}), row_tolerance=2.0)
    monkeypatch.chdir(tmp_path)
    missing = tmp_path / "missing.opt"
    monkeypatch.setenv("EPCSAFT_IPOPT_OPTIONS_FILE", str(missing))
    with pytest.raises(ParameterError, match="EPCSAFT_IPOPT_OPTIONS_FILE") as failure:
        solve_equilibrium(model, loose)
    assert str(missing) in str(failure.value)
    # Public continuation raises the corrector's failure with the same type and text.
    with pytest.raises(ParameterError) as continued:
        equilibrium.continue_equilibrium(model, loose, Problem(phases=[Phase("L", kind="liquid")], T=301.0, P=1.0e5,
                                                               feed=Amounts({"methane": 0.5, "ethane": 0.5}), row_tolerance=2.0),
                                          equilibrium.Continuation(initial_step=0.5, minimum_step=0.5, max_steps=2, max_retries_per_step=1))
    assert str(continued.value) == str(failure.value)
    monkeypatch.setenv("EPCSAFT_IPOPT_OPTIONS_FILE", str(tmp_path / "diagnostic.opt"))
    for option, fatal in (("bogus_option 1", True), ("linear_solver custom", True), ("max_iter 0", False)):
        (tmp_path / "diagnostic.opt").write_text(option + "\n")
        result = solve_equilibrium(model, loose)
        if not fatal:
            assert result.success and math.isclose(result.amounts[0], 1.0)
            diagnostic = result.ipopt_diagnostics
            assert diagnostic is not None and diagnostic.callbacks == 1
            assert diagnostic.first_restoration_iteration is None and diagnostic.restoration_entries == 0
            point = diagnostic.failed_point
            assert point is not None and diagnostic.last is not None
            assert result.solver_status == "MAXITER_EXCEEDED"
            assert point.tnlp_upper_multipliers == [1.0, 1.0, 0.0, 0.0]
            assert point.tnlp_lower_multipliers == [1.0, 1.0, 1.0, 0.0]
            assert point.coordinate_scale == [1.0] * 4 and len(result.coordinates) == 6
            assert len(point.rows) == 6 and point.constraint_rows == [3, 4, 5]
            assert point.declaration.phases[0].name == "L"
            continue
        assert not result.success and result.amounts == [] and result.mole_fractions == []
        # The fallback rows meet the criterion: the fatal return alone withholds the state.
        assert result.requested_tolerance_met is True and result.convergence.stop == Stop.infeasible


def test_supplied_charged_trials_count_only_on_their_liquid_side() -> None:
    # ALG-STABILITY, #568: under ion suppression a charged trial counts only at a stable root of its own composition
    # on the liquid side of that composition's loop. The salt-rich sole root carries its loop sample; half its
    # density and the vapor root are refused with the named cause.
    species = ("water", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(
        parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=species,
    ))
    declaration = Problem(T=298.15, P=1e5, row_tolerance=1e-10,
        feed=Amounts(dict(zip(species, (0.98, 0.01, 0.01)))), phases=[Phase("L", kind="liquid")])
    central = solve_equilibrium(model, declaration)
    assert central.success

    def trial(x: list[float], density: float) -> _core.PhaseSpec:
        spec = declaration._native(model).phases[0]
        spec.support, spec.composition_guess = [0, 1, 2], x
        spec.packing_guess = model._model.packing_fraction_coefficient(298.15, x) * density
        return spec
    water, salt = list(central.mole_fractions), [0.1, 0.45, 0.45]
    vapor = model.state(298.15, P=1e5, x=water, phase="vapor").molar_density
    root = model.state(298.15, P=1e5, x=salt, phase="liquid").molar_density
    options = equilibrium.StabilityOptions()
    options.evaluate_supplied_trials, options.trials = True, [trial(water, central.molar_densities[0]),
        trial(water, vapor), trial(salt, root), trial(salt, root / 2)]
    liquid, gas, rich, half = equilibrium.stability_test(
        equilibrium.compile_problem(model, declaration), central, options).trials
    assert liquid.evidence == rich.evidence == "evaluated" and "tpd_over_rt" in liquid.quantities
    assert rich.quantities["negative_slope_density_mol_m3"] < root
    for refused in (gas, half):
        assert refused.evidence == "unresolved" and "tpd_over_rt" not in refused.quantities
        assert refused.message.endswith("charged trial outside the condensed domain of density-independent permittivity")


def test_discovery_retains_the_three_liquid_rank_limit_state() -> None:
    # #472 F2.3, retained neutral case 4 at 10 MPa, before replacement was available.
    model = Mixture(Parameters.from_json(
        Path(__file__).parents[1] / "cases/phase-stability-cutover/inputs/phase-stability-neutral-ternary.json"))
    found = solve_equilibrium(model, Problem(T=300., P=1e7, feed=Amounts(dict.fromkeys(model.component_ids, 1 / 3)),
                                            phases=equilibrium.Discover()))
    assert found.success and found.phase_count == 3 and found.discovery is not None
    assert found.discovery.rounds[-1].no_descent_in_trial_set
    assert found.objective == pytest.approx(4.853173166818561, rel=1e-10)
    for i, (amount, density, fractions) in zip(sorted(range(3), key=found.molar_densities.__getitem__), (
        (0.39309814401928445, 14363.587590277022, (0.1252784457010974, 0.10104191035062793, 0.7736796439482747)),
        (0.33029385988806215, 16185.259668288058, (0.09594092209275744, 0.846663597111521, 0.05739548079572145)),
        (0.2766079960926533, 18739.231839494783, (0.9124751089221247, 0.05049079776054252, 0.03703409331733283)),
    ), strict=True):
        assert found.amounts[i] == pytest.approx(amount, rel=1e-10)
        assert found.molar_densities[i] == pytest.approx(density, rel=1e-10)
        assert found.phase_mole_fractions(i) == pytest.approx(fractions, rel=1e-10)


def test_disjoint_vapors_supply_a_conserving_mixed_witness() -> None:
    model = mixture()
    problem = Problem(T=300., P=1e5, feed=Amounts(dict.fromkeys(model.component_ids, 0.5)), phases=[
        Phase(name, kind="vapor", support=[name], composition_guess=[1.]) for name in model.component_ids])
    parent = solve_equilibrium(model, problem)
    assert parent.success and parent.discovery is None
    report = equilibrium.stability_test(equilibrium.compile_problem(model, problem), parent)
    assert report.witnesses
    trial = report.witnesses[0]
    assert trial.donor is None
    assert trial.quantities["split_delta_g_over_rt"] < -trial.quantities["split_error_estimate_over_rt"]
    # Each pure donor retains its molar volume and supplies exactly its component in the trial.
    seed = trial.split_coordinates
    for i, amount in enumerate(parent.amounts):
        remaining = seed[3 * i + 1]
        assert 0 < remaining < amount
        assert math.isclose(remaining + seed[8] * math.exp(seed[6 + i]), amount, rel_tol=0, abs_tol=1e-12)
        assert math.isclose(math.exp(seed[3 * i + 2]), parent.packing_fractions[i], rel_tol=1e-10)


@pytest.mark.parametrize("mode", ["full", "fast"])
def test_ionic_discovery_reproduces_the_declared_split(mode: str) -> None:
    # #568 F1: Khudaida Figure 2 point 7, Discover() from the feed against the declared cold two-liquid solve
    # (case-6 comparison, 1e-9); its ion partition lowers G below the neutral-only value -8.662995081104183.
    names = ("water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(
        parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=names))
    feed = Amounts(dict(zip(names, (0.646925133827633, 0.07045345803743744, 0.22564721508764596,
                                    0.028487096523641797, 0.028487096523641797))))
    declared = solve_equilibrium(model, Problem(T=293.15, P=1e5, feed=feed, row_tolerance=1e-10, phases=[
        Phase("Lw", kind="liquid", composition_guess=(0.80, 0.05, 0.05, 0.05, 0.05)),
        Phase("Lo", kind="liquid", composition_guess=(0.20, 0.10, 0.6998, 0.0001, 0.0001))]))
    found = solve_equilibrium(model, Problem(T=293.15, P=1e5, feed=feed, row_tolerance=1e-10, phases=equilibrium.Discover(mode=mode)))
    assert declared.success and found.success and found.requested_tolerance_met and found.phase_count == 2
    pairs = [found.mole_fractions[5 * order[p] + i] - declared.mole_fractions[5 * p + i]
             for order in ((0, 1), (1, 0)) for p in range(2) for i in range(5)]
    assert min(max(abs(d) for d in pairs[:10]), max(abs(d) for d in pairs[10:])) <= 1e-9
    assert abs(found.objective - declared.objective) <= 1e-9 * max(1.0, abs(declared.objective))
    assert found.objective < -8.662995081104183
    if mode == "fast":
        exhausted = solve_equilibrium(model, Problem(T=293.15, P=1e5, feed=feed, row_tolerance=1e-10,
            phases=equilibrium.Discover(mode="fast", declaration_budget=1)))
        assert not exhausted.success and not exhausted.amounts and not exhausted.mole_fractions
        record = exhausted.discovery
        assert record is not None and record.termination == "incomplete" and record.candidate.success
        assert record.declaration_roles == ["initial"]
        trial = record.rounds[0].trials[0]
        assert trial.resolved_descent and abs(trial.quantities["charge_residual"]) <= 1e-12
        assert trial.quantities["tpd_over_rt"] < -trial.quantities["descent_error_estimate_over_rt"]


@pytest.mark.parametrize("delta", [3e-11, 1e-10])
def test_feed_charge_follows_the_state_rule(delta: float) -> None:
    # #584: Khudaida Figure 2 point 1 with sodium raised by delta. The feed charge is 7.8e-13 (admitted, and every
    # returned phase must pass Mixture.state) or 2.6e-12 (refused) in mole fraction against the 1e-12 state rule.
    names = ("water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion")
    model = Mixture(Parameters.from_json(
        parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=names))
    feed = [0.7295582904360919, 0.013336215598851255, 0.20495308450174893, 0.02607620473165392, 0.02607620473165392]
    feed[3] *= 1 + delta
    problem = Problem(T=293.15, P=1e5, feed=Amounts(dict(zip(names, feed))), row_tolerance=1e-10, phases=[
        Phase("Lw", kind="liquid", composition_guess=(0.80, 0.05, 0.05, 0.05, 0.05)),
        Phase("Lo", kind="liquid", composition_guess=(0.20, 0.10, 0.6998, 0.0001, 0.0001))])
    if delta > 5e-11:
        with pytest.raises(ParameterError, match="feed carries net z"):
            solve_equilibrium(model, problem)
        return
    result = solve_equilibrium(model, problem)
    assert result.success and result.requested_tolerance_met and result.phase_count == 2 and result.temperature is not None
    for phase in range(2):
        model.state(result.temperature, rho=result.molar_densities[phase], x=result.phase_mole_fractions(phase))


def test_omitted_vapor_support_is_the_zero_charge_components() -> None:
    """#438: the default bubble_point vapor holds only zero-charge components. NaCl 1 mol/kg at 373.15 K (Held 2008
    packet 4) and packet-3 MEA at 318.15 K equal the explicit neutral vapor and the pressures retained from it on
    the unchanged Engine (numerical verification, not validation); the ions stay in the balanced liquid. Full-width
    guesses and starts map onto the neutral vapor, an omitted vapor trial resolves to it, and an explicit charged
    vapor is refused before the reference calculation that would otherwise fail at 400 K."""
    nacl = ("water", "sodium-cation", "chloride-anion")
    salt = Mixture(Parameters.from_json(parameters_json("held-cameretti-sadowski-2008", 4), components=nacl))
    mea = Mixture(Parameters.from_mapping(mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 3)), components=MEA))
    reactions = _mea_flash(0.).reactions
    cases: list[tuple[Mixture, float, Amounts | Molalities, Sequence[equilibrium.Reaction], float, int]]
    cases = [(salt, 373.15, Molalities({"sodium-cation": 1., "chloride-anion": 1.}, solvent=("water",), solvent_mass_kg=1.),
              (), 97924.5272181854, 1)]
    cases += [(mea, 318.15, Amounts({"carbon-dioxide": a * 9.7292821, "monoethanolamine": 9.7292821, "water": 76.9751925}),
               reactions, p, 3) for a, p in ((.1, 7286.707555004345), (.3, 7427.553577760993), (.5, 7522.2862426425445))]
    for model, T, feed, chemistry, pressure, neutral in cases:
        n = len(model.component_ids)
        default, explicit = (equilibrium.bubble_point(liquid=Phase("L", kind="liquid"), T=T, feed=feed, reactions=chemistry)
                             for _ in range(2))
        assert isinstance(explicit.phases, tuple)
        explicit.phases[1].support = model.component_ids[:neutral]
        compiled = equilibrium.compile_problem(model, default)
        assert [r.index for r in compiled.rows if r.kind == _core.RowKind.Chemical and r.phase == 1] == list(range(neutral))
        result, reference = solve_equilibrium(model, default), solve_equilibrium(model, explicit)
        assert result.success and reference.success, result.message
        assert type(result.temperature) is float and type(result.pressure) is float and reference.pressure is not None
        assert abs(result.pressure - pressure) <= 1e-10 * pressure and abs(result.pressure - reference.pressure) <= 1e-10 * pressure
        for key in ("amounts", "mole_fractions", "molar_densities"):
            for x, y in zip(getattr(result, key), getattr(reference, key), strict=True):
                assert abs(x - y) <= 1e-10 * max(abs(x), abs(y), 1e-14), key
        assert result.amounts[1] == 0. and result.mole_fractions[n + neutral:] == [0.] * (n - neutral)
        x = dict(zip(model.component_ids, (result.amounts[0] * v for v in result.mole_fractions[:n]), strict=True))
        balances = [(x["sodium-cation"], 1.), (x["chloride-anion"], 1.)] if model is salt else [
            (x["carbon-dioxide"] + x["carbamate-anion"] + x["bicarbonate-anion"] + x["carbonate-anion"],
             feed.values["carbon-dioxide"]),
            (x["monoethanolamine"] + x["protonated-monoethanolamine"] + x["carbamate-anion"], 9.7292821),
            (x["protonated-monoethanolamine"] + x["hydronium-cation"], x["carbamate-anion"] + x["bicarbonate-anion"]
             + 2. * x["carbonate-anion"] + x["hydroxide-anion"])]
        for amount, target in balances:
            assert abs(amount - target) <= 1e-10 * target
    guess, vapor = ([*head, *[0.] * (n - neutral)] for head in ([.3, .3, .4], reference.mole_fractions[n:n + neutral]))
    start = equilibrium.EquilibriumStart(compositions=[result.mole_fractions[:n], vapor])
    narrow = equilibrium.EquilibriumStart(compositions=[result.mole_fractions[:n], vapor[:neutral]])
    pairs = ((solve_equilibrium(mea, _mea_flash(5918.5286, Phase("V", kind="vapor", composition_guess=guess))),
              solve_equilibrium(mea, _mea_flash(5918.5286, Phase("V", kind="vapor", support=MEA[:3],
                                                                 composition_guess=guess[:neutral])))),
             *(equilibrium.solve_equilibrium_starts(mea, problem, [seed], equilibrium.EquilibriumWorkLimits()).results
               for problem, seed in ((default, start), (explicit, narrow))))
    for full, reduced in (pairs[0], (pairs[1][0], pairs[2][0])):
        assert full is not None and reduced is not None and full.success
        assert full.pressure is not None and reduced.pressure is not None
        assert [full.iterations, full.evaluations] == [reduced.iterations, reduced.evaluations]
        for x, y in zip([full.pressure, *full.amounts], [reduced.pressure, *reduced.amounts], strict=True):
            assert abs(x - y) <= 1e-10 * max(abs(x), abs(y))
    options = equilibrium.StabilityOptions()
    vapor_trial = _core.PhaseSpec()
    vapor_trial.kind = _core.PhaseKind.Vapor
    options.trials = [vapor_trial]
    salt_default = equilibrium.bubble_point(liquid=Phase("L", kind="liquid"), T=373.15, feed=cases[0][2])
    salt_result = solve_equilibrium(salt, salt_default)
    report = equilibrium.stability_test(equilibrium.compile_problem(salt, salt_default), salt_result, options)
    assert report.trials[0].phase.support == [0]
    law = equilibrium.ReactionLogPolynomial(math.log(1e-8), 0., 0., 0., 298.15, 250., 350., "analytic-source")
    ionic = Mixture(aqueous_electrolyte())
    for T, support, error, message in ((373.15, ("water", "sodium-cation"), DeclarationError, "charged component index 1"),
                                       (400., ("s0", "s1"), DeclarationError, "charged component index 1"),
                                       (400., ("s0",), ParameterError, "reference_unavailable")):
        model, values = (salt, {"water": 1.}) if T == 373.15 else (ionic, {"s0": 1., "s1": 1e-6, "s2": 1e-6})
        refused = equilibrium.bubble_point(liquid=Phase("L", kind="liquid"), T=T, feed=Amounts(values), reactions=() if model is salt else [
            equilibrium.Reaction({"s0": -1., "s1": 1., "s2": 1.}, correlation=law, reference=equilibrium.ReactionReference(
                equilibrium.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, None))])
        assert isinstance(refused.phases, tuple)
        refused.phases[1].support = support
        if model is ionic:
            refused.neutral_reference = equilibrium.NeutralReference(
                solvent="s0", solute_molality_ratios={"s1": 1., "s2": 1.}, standard_molality_mol_per_kg=1.)
        with pytest.raises(error, match=message):
            equilibrium.compile_problem(model, refused)


def test_mid_dome_flash_returns_the_split() -> None:
    """#314 review: without ln eta bounds this two-phase flash fell to the trivial point."""
    result = solve_equilibrium(mixture(), Problem(
        phases=[Phase("V", kind="vapor"), Phase("L", kind="liquid")],
        T=250.0, P=3.75e6, feed=Amounts({"methane": 0.3, "ethane": 0.7})))
    assert result.success, result.message
    vapor, liquid = result.mole_fractions[0], result.mole_fractions[2]  # methane, phase-major
    assert vapor - liquid > 0.1 and 0.0 < result.amounts[0] < 1.0


def test_ideal_mole_fraction_species_order_and_amount_transport() -> None:
    model = equilibrium.IdealMoleFraction(("H3O+", "water", "OH-"), (1, 0, -1))
    reaction = equilibrium.Reaction({"water": -2, "OH-": 1, "H3O+": 1}, correlation=equilibrium.ReactionLogPolynomial(
        a=132.899, b=-13445.9, c=-22.4773, d=0.0, reference_temperature=1.0,
        temperature_min=273.0, temperature_max=498.0,
        standard_state_id=equilibrium.IDEAL_MOLE_FRACTION_STANDARD_STATE_ID,
    ))
    declared = Problem(T=298.15, P=100000.0, feed=Amounts({"water": 1.0}),
                       phases=[Phase("L", kind="liquid")], reactions=[reaction], row_tolerance=1e-10)
    result = solve_equilibrium(model, declared)
    assert result.success and result.requested_tolerance_met
    assert result.mole_fractions[1] > 0.99
    assert result.mole_fractions[0] == pytest.approx(result.mole_fractions[2], rel=1e-10)
    assert result.molar_densities == result.packing_fractions == []
    labels = ["ln(n[component 0]/N_feed)", "ln(n[component 1]/N_feed)", "ln(n[component 2]/N_feed)"]
    assert equilibrium.compile_problem(model, declared).coordinate_labels() == labels  # F10: the ideal amount chart


@pytest.mark.parametrize("case", range(3))
def test_ideal_molarity_carbonate_reference(case: int) -> None:
    import csv
    import json

    source = Path(__file__).resolve().parents[3] / (
        "engine/tests/cases/2018-iapws/inputs/cases/carbonate-complexation/results/data/ideal-carbonate-reference.csv"
    )
    with source.open() as stream:
        reference = list(csv.DictReader(stream))[case]
    ids = ("water", "H+", "OH-", "H2CO3*", "HCO3-", "CO3--", "Na+")
    model = equilibrium.IdealMoleFraction(ids, (0, 1, -1, 0, -1, -2, 1), activity_basis="molarity",
                                        solution_volume_m3=0.001, unit_activity_solvent="water")
    assert (model.activity_basis, model.solution_volume_m3, model.unit_activity_solvent) == ("molarity", 0.001, "water")
    reactions = tuple(equilibrium.Reaction(nu, equilibrium_constant=10.0**power) for nu, power in (
        ({"water": -1, "H+": 1, "OH-": 1}, -13.995),
        ({"H2CO3*": -1, "H+": 1, "HCO3-": 1}, -6.345),
        ({"HCO3-": -1, "H+": 1, "CO3--": 1}, -10.329),
    ))
    outputs = []
    for water in (55.5, 27.75):
        feed = {"water": water, ids[3 + case]: 0.001, "Na+": case * 0.001}
        problem = Problem(T=298.15, P=100000, phases=(Phase("L", kind="liquid"),),
                          feed=Amounts(feed), reactions=reactions, row_tolerance=1e-12)
        result = equilibrium.solve_equilibrium(model, problem)
        assert result.success
        amounts = {key: result.amounts[0] * result.mole_fractions[i] for i, key in enumerate(ids)}
        columns = ("H3O_M", "OH_M", "H2CO3star_M", "HCO3_M", "CO3_M")
        values = {column: amounts[key] for column, key in zip(columns, ids[1:6], strict=True)}
        values["pH"] = -math.log10(amounts["H+"])
        for key, value in values.items():
            expected = float(reference[key])
            assert math.isfinite(value) and value > 0
            assert abs(value - expected) <= 1e-8 and abs(value / expected - 1) <= 1e-8
        defects = {"carbon_M": sum(amounts[key] for key in ids[3:6]) - 0.001,
                   "charge_M": amounts["H+"] + amounts["Na+"] - amounts["OH-"] - amounts["HCO3-"] - 2 * amounts["CO3--"],
                   "sodium_M": amounts["Na+"] - case * 0.001, "solvent_M": amounts["water"] + amounts["OH-"] - water}
        assert all(abs(v) <= 1e-10 for v in defects.values())
        if case == 0:
            assert amounts["Na+"] == 0
        for read in equilibrium.reaction_activities(model, result):
            assert read.basis == equilibrium.IDEAL_MOLARITY_STANDARD_STATE_ID
            assert read.species.activities[0] == 1
            for i in range(1, len(ids)):
                assert read.species.activities[i] == pytest.approx(amounts[ids[i]], rel=1e-12, abs=0)
        outputs.append(values)
        print("carbonate-result=" + json.dumps({"case": reference["case_id"], "water_mol": water, "values": values,
              "reference": {k: float(reference[k]) for k in values}, "defects": defects, "rows": result.residuals,
              "minimum_positive_mol": min(v for v in amounts.values() if v > 0), "rank": result.jacobian_rank}))
    for key in outputs[0]:
        assert outputs[1][key] == pytest.approx(outputs[0][key], rel=1e-8, abs=0)


@pytest.mark.parametrize("limits", [{"declaration_budget": 0}, {"declaration_budget": 2}, {"trial_budget": 0}])
def test_fast_discovery_budget_cannot_publish_the_methane_ethane_parent(limits: dict[str, int]) -> None:
    found = solve_equilibrium(mixture(), Problem(T=190.0, P=1e6,
        feed=Amounts({"methane": 0.5, "ethane": 0.5}), phases=equilibrium.Discover(mode="fast", declaration_budget=limits.get("declaration_budget"),
            trial_budget=limits.get("trial_budget"))))
    assert not found.success and not found.amounts and not found.mole_fractions and not found.molar_densities
    record = found.discovery
    if limits.get("declaration_budget") == 0:
        assert record is not None and record.termination == "incomplete" and not record.candidate.success
        assert "declaration budget exhausted" in found.message
        assert not record.declarations and not record.rounds and not found.packing_fractions
        assert all(record.work.get(key, 0) == 0 for key in ("declaration_invocations", "declaration_newton_attempts", "trial_invocations"))
        assert any("entire trial search" in item and "positive-neutral-base" in item and "near-pure" in item
                   and "ideal-gas" in item for item in record.unsearched)
        return
    assert record is not None and record.termination == "incomplete" and record.candidate.success
    assert record.declaration_roles == ["initial", "initial"] and record.unsearched
    assert len(record.rounds) == 1 and not record.rounds[0].completed
    if "trial_budget" in limits:
        assert not record.rounds[0].trials and record.work.get("trial_invocations", 0) == 0
    else:
        assert any(t.resolved_descent for t in record.rounds[0].trials)
        assert "declaration budget" in found.message


def test_fast_tested_flags_the_missed_third_liquid_and_leaves_a_stable_split() -> None:
    # Post-flash check on the fast split: Full's endpoint trial set flags the 10 MPa three-liquid case
    # (tpd/RT ~ -6.9e-2) and passes methane/ethane 190 K 1 MPa with the fast state unchanged.
    ternary = Mixture(Parameters.from_json(
        Path(__file__).parents[3] / "engine/tests/cases/phase-stability-cutover/inputs/phase-stability-neutral-ternary.json"))
    feed = Amounts(dict.fromkeys(ternary.component_ids, 1 / 3))
    missed = solve_equilibrium(ternary, Problem(T=300.0, P=1e7, feed=feed, phases=equilibrium.Discover(mode="fast-tested")))
    record = missed.discovery
    assert record is not None and not missed.success and not missed.amounts
    assert record.termination == "descent_after_split" and record.candidate.phase_count == 2
    assert any(t.resolved_descent and t.quantities["tpd_over_rt"] < -1e-2 for t in record.rounds[1].trials)

    # An incomplete Full check must return incomplete even when a partial trial sees descent (ADR 0017).
    partial = solve_equilibrium(ternary, Problem(T=300.0, P=1e7, feed=feed,
        phases=equilibrium.Discover(mode="fast-tested", trial_budget=2)))
    record = partial.discovery
    assert record is not None and not partial.success and not partial.amounts
    assert record.termination == "incomplete" and record.candidate.success and record.candidate.phase_count == 2
    assert len(record.rounds) == 2 and not record.rounds[-1].completed
    assert any(t.resolved_descent for t in record.rounds[-1].trials)
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    plain, tested = (solve_equilibrium(mixture(), Problem(T=190.0, P=1e6, feed=feed, phases=equilibrium.Discover(mode=mode)))
                     for mode in ("fast", "fast-tested"))
    assert tested.success and tested.discovery is not None
    assert tested.discovery.declaration_roles[-1] == "k-seed"
    assert len(tested.discovery.rounds) == 1 and tested.discovery.rounds[0].no_descent_in_trial_set
    assert "post-flash stability" in plain.discovery.unsearched and "post-flash stability" not in tested.discovery.unsearched  # type: ignore[union-attr]
    assert tested.mole_fractions == plain.mole_fractions and tested.amounts == plain.amounts

    # A one-trial budget admits the split but leaves its Full check unfinished.
    limited = solve_equilibrium(mixture(), Problem(T=190.0, P=1e6, feed=feed,
        phases=equilibrium.Discover(mode="fast-tested", trial_budget=1)))
    record = limited.discovery
    assert not limited.success and not limited.amounts and record is not None
    assert record.termination == "incomplete" and record.candidate.success and record.candidate.phase_count == 2
    assert len(record.rounds) == 2 and not record.rounds[-1].completed
    assert "post-flash stability" in record.unsearched


@pytest.mark.parametrize(("water", "pressure"), [(0.6, 1e5), (0.9, 3325.0)])
def test_flash_resolves_declared_water_isobutanol_descent(water: float, pressure: float) -> None:
    # #647 case 1 loses its declared vapor at 1 bar. Also exercise a metastable
    # L+V split with the same model below its fitted pressure (numerical test only).
    model = Mixture(Parameters.from_json(
        parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=("water", "isobutanol")))
    feed = Amounts({"water": water, "isobutanol": 1 - water})
    phases = [Phase("L", kind="liquid")]
    if pressure != 1e5:
        phases.append(Phase("V", kind="vapor"))
    declaration = Problem(T=293.15, P=pressure, feed=feed, phases=phases)

    def declared() -> equilibrium.EquilibriumResult:
        with _core.Capture() as capture:
            result = (equilibrium.tp_flash(model, T=293.15, P=pressure, feed=feed) if len(phases) == 2
                      else solve_equilibrium(model, declaration))
        assert result.success and result.discovery is None
        assert not any(span.name in ("tangent_plane_trial", "stability_test", "phase_discovery_declaration", "discovery_k_seed")
                       for span in capture.spans)
        return result

    parent = declared()
    with _core.Capture() as test_capture:
        report = equilibrium.stability_test(equilibrium.compile_problem(model, declaration), parent)
    assert report.descent == "resolved_descent"
    assert sum(span.name == "tangent_plane_trial" for span in test_capture.spans) == int(report.work["trial_invocations"]) > 0
    margin = sum(q["amount_mol"] * (q["association_energy_estimate_over_rt"] + q["euler_defect_over_rt"]
                 + q["summation_estimate_over_rt"]) for q in report.present_phases)
    with _core.Capture() as flash_capture:
        result = equilibrium.flash(model, T=293.15, P=pressure, feed=feed)
    assert result.success and result.objective < parent.objective - margin
    record = result.discovery
    assert record is not None and record.mode == _core.DiscoveryMode.Full
    assert sum(span.name == "tangent_plane_trial" for span in flash_capture.spans) == int(record.work["trial_invocations"]) > 0
    assert record.rounds[-1].completed and record.rounds[-1].descent == "no_witness"
    assert declared().objective == parent.objective


def test_fast_flash_checks_single_phase_even_at_rank_one() -> None:
    model = Pure(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",)))
    feed = Amounts({"methane": 1.0})
    result = equilibrium.flash(model, T=300.0, P=1e5, feed=feed, mode="fast")
    record = result.discovery
    assert result.success and result.phase_count == 1 and record is not None
    assert record.mode == _core.DiscoveryMode.FastTested and record.termination == "no_admitted_split"
    first, endpoint = record.rounds
    assert first.no_descent_in_trial_set and endpoint.completed and endpoint.no_descent_in_trial_set
    assert [trial.seed for trial in endpoint.trials] == ["positive-neutral-base"] * 2
    assert "post-flash stability" not in record.unsearched

    exact_budget = int(first.work["trial_invocations"] + endpoint.work["trial_invocations"])
    assert exact_budget == 4
    exact = solve_equilibrium(model, Problem(T=300.0, P=1e5, feed=feed, phases=equilibrium.Discover(
        mode="fast-tested", trial_budget=exact_budget)))
    exact_record = exact.discovery
    assert exact.success and exact_record is not None
    assert exact_record.termination == "no_admitted_split" and exact.amounts == result.amounts
    assert exact.objective == result.objective and exact_record.rounds[-1].completed
    assert int(exact_record.work["trial_invocations"]) == exact_budget

    limited = solve_equilibrium(model, Problem(T=300.0, P=1e5, feed=feed, phases=equilibrium.Discover(
        mode="fast-tested", trial_budget=exact_budget - 1)))
    record = limited.discovery
    assert not limited.success and not limited.amounts and record is not None
    assert record.termination == "incomplete" and record.candidate.success and record.candidate.amounts == result.amounts
    assert not record.rounds[-1].completed and record.rounds[-1].work["trial_invocations"] == 1


def test_flash_mode_and_native_discovery_refusals() -> None:
    model = mixture()
    feed = Amounts({"methane": 0.5, "ethane": 0.5})
    with pytest.raises(ValueError, match="flash mode"):
        equilibrium.flash(model, T=190.0, P=1e6, feed=feed, mode="fast-tested")
    with pytest.raises(TypeError, match="phases"):
        equilibrium.flash(model, T=190.0, P=1e6, feed=feed, phases=[])  # type: ignore[call-arg]
    with pytest.raises(ParameterError, match="discovery requires .*fixed positive T/P"):
        equilibrium.flash(model, T=Free(190.0), P=1e6, feed=feed, enthalpy_j=0.0)
