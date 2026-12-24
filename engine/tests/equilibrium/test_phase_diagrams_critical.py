"""Public phase sections and critical loci on the #473 native reference packets."""
import json

import pytest

from epcsaft import DomainWarning, Mixture, ParameterError, Parameters, Pure
from epcsaft import equilibrium as eq
from tests.equilibrium.test_continuation import mixture
from tests.equilibrium.test_cross_association_declarations import document
from tests.equilibrium.test_neutral_coexistence import cross_model
from tests.packets import parameters_json

# Same-engine section agreement from #473, including the near-zero fraction floor.
REL, ABS = 1e-10, 1e-12


def gross() -> Mixture:
    # Gross 2002 A1 uses the P11 pure and Wolbach-Sandler records with k_ij = 0.
    data = document(rule=True)
    data["pairs"][0]["coefficients"][0]["value"]["magnitude"] = 0.
    return Mixture(Parameters.from_mapping(data))


def packet(ternary: bool = False) -> Mixture:
    ids = ("water", "ethanol", "isobutanol") if ternary else ("water", "isobutanol")
    return Mixture(Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7), components=ids))


def phase(kind: str, x: float, density: float) -> eq.PhaseSeed:
    return eq.PhaseSeed(kind, [x, 1. - x], density)


def azeotrope(t: float, p: float) -> eq.DiagramSeed:
    return eq.DiagramSeed(t, p, [phase("liquid", .81, 18800.), phase("vapor", .81, 30.)])


def bounded(*seeds: eq.DiagramSeed) -> eq.DiagramOptions:
    options = eq.DiagramOptions(seeds=seeds, max_searches=1, max_branches=4)
    options.line.arc.max_steps = 6
    return options


def check_line(line: eq.SegmentResult, phases: int) -> None:
    assert isinstance(line, eq.SegmentResult) and line.success, line.stop
    assert line.work.attempts > 0
    if phases == 3:  # Packet 7 was fitted at 293.15 K only.
        assert line.domain_violations and any(d.variable == "temperature" for d in line.domain_violations)
    else:
        assert line.domain_violations is None
    assert len(line.states) > 1
    for state in line.states:
        assert isinstance(state, eq.EquilibriumResult) and state.success
        assert state.declaration is not None and len(state.declaration.phases) == phases
        assert len(state.molar_densities) == phases


def test_pure_and_mixture_critical_modes() -> None:
    propane = Pure(Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",)))
    pure = eq.critical_point(propane, T_guess=375., P_guess=1e6, rho_guess=5000.)
    assert pure.success and pure.temperature == pytest.approx(375.14002748147936, rel=1e-8)  # teqp
    model = cross_model("C2")
    with pytest.raises(ParameterError, match="feed"):
        eq.critical_point(model, T_guess=480., P_guess=5e6, rho_guess=4700.)
    auto = eq.critical_point(model, T_guess=480., P_guess=5e6, rho_guess=4700., feed=[.5, .5])
    assert auto.success and auto.critical is not None, auto.message
    assert auto.declaration is not None
    assert eq.derivative(model, auto, "Temperature", ("feed_amounts_mol", 0)).action is not None
    assert eq.stability_test(eq.compile_problem(model, auto.declaration), auto).parent_coordinates
    explicit = eq.critical_point(model, T_guess=480., P_guess=5e6, rho_guess=4700.,
                                 feed={"ethanol": .5, "butane": .5}, mode_guess=auto.critical.mode)
    for point in (auto, explicit):
        assert point.success and point.critical is not None and point.domain_violations is None
        # C2 equimolar independent reference from critical_loci::c2.
        assert (point.temperature, point.pressure, *point.molar_densities) == pytest.approx(
            (468.3269228816098, 6263253.226963902, 5209.6343102081355), rel=1e-8)
        assert abs(point.critical.eigenvalues[0]) <= point.critical.zero_band


def check_line_replay(model: Mixture, state: eq.EquilibriumResult) -> None:
    assert state.declaration is not None
    replay = eq.solve_equilibrium(model, state.declaration, start=state)
    assert replay.success, replay.message
    assert (replay.temperature, replay.pressure) == pytest.approx(
        (state.temperature, state.pressure), rel=REL, abs=ABS)


def test_critical_line_releases_composition() -> None:
    model = cross_model("C2")
    seed = eq.CriticalSeed(eq.DiagramSeed(468.327, 6263253., [phase("liquid", .5, 5209.63)]))
    line = eq.critical_line(model, seed, options=eq.LineOptions(target=("lever:0", .4)))
    check_line(line, 1)
    assert all(s.critical is not None for s in line.states)
    assert line.states[-1].phase_mole_fractions(0)[0] == pytest.approx(.9)
    for state in line.states:
        check_line_replay(model, state)


def check_ties(section: eq.PhaseDiagramResult, n: int) -> None:
    assert section.work.attempts > 0
    if n == 3:
        assert section.domain_violations and any(d.value == 364. for d in section.domain_violations)
    else:
        assert section.domain_violations is None
    branch = next(b for b in section.branches if len(b.states) > 1)
    assert isinstance(branch.trace, eq.SegmentResult) and branch.work.attempts > 0
    for state in branch.states:
        x, y = state.phase_mole_fractions(0), state.phase_mole_fractions(1)
        assert len(x) == len(y) == n
        assert (sum(x), sum(y)) == pytest.approx((1., 1.), rel=REL)
        a, b = state.molar_densities
        assert a > 0 and b > 0 and a != b


@pytest.mark.parametrize(("t", "p", "isotherm"), [(343.15, 73378., True), (351.21, 101325., False)])
def test_gross_binary_sections_reproduce_azeotrope_as_ordinary_bubble(t: float, p: float, isotherm: bool) -> None:
    model = gross()
    options = bounded(azeotrope(t, p))
    options.line.target = ("lever:0", -.025)  # First direction brackets the equal-composition point.
    section = eq.binary_phase_diagram(model, T=t if isotherm else None, P=None if isotherm else p,
                                      options=options)
    check_ties(section, 2)
    assert [a.component for a in section.pure if a.result is not None] == [0, 1]
    point = next(a.result for a in section.points if a.kind == eq.SpecialPoint.Azeotrope)
    assert point is not None and point.success and point.temperature is not None
    assert (point.temperature if isotherm else point.pressure) == pytest.approx(t if isotherm else p, rel=REL)
    x = point.phase_mole_fractions(0)
    bubble = eq.Problem(T=point.temperature, P=eq.Free(p), feed=eq.Amounts(dict(zip(model.component_ids, x, strict=True))),
                        phases=[eq.Phase("L", kind="liquid"),
                                eq.Phase("V", kind="vapor", amount=eq.Pinned(0.), composition_guess=[.8, .2])])
    direct = eq.solve_equilibrium(model, bubble)
    assert direct.success, direct.message
    assert direct.pressure == pytest.approx(point.pressure, rel=REL)
    assert direct.phase_mole_fractions(1) == pytest.approx(x, rel=REL, abs=ABS)
    assert point.phase_mole_fractions(1) == pytest.approx(x, rel=REL, abs=ABS)


def check_replay(model: Mixture, state: eq.EquilibriumResult) -> None:
    declaration = state.declaration
    assert declaration is not None
    assert (declaration.temperature.value, declaration.pressure.value) == (state.temperature, state.pressure)
    assert declaration.feed.values == state.solved_feed_mol
    compiled = eq.compile_problem(model, declaration)
    with pytest.warns(DomainWarning, match="temperature"):
        replay = eq.solve_equilibrium(model, declaration, start=state, prepared=compiled)
    assert replay.success, replay.message
    assert replay.mole_fractions == pytest.approx(state.mole_fractions, rel=REL, abs=ABS)


def test_packet7_sigma_terms_and_three_phase_invariant() -> None:
    seed = eq.DiagramSeed(364.2, 98214., [
        phase("liquid", .65, 23000.), phase("liquid", .975, 49000.), phase("vapor", .73, 33.)])
    model = packet()
    with pytest.warns(DomainWarning, match="temperature"):
        section = eq.binary_phase_diagram(model, T=364.2, options=bounded(seed))
    assert len(section.pure) == 2
    for attempt in section.pure:
        pure = Pure(Parameters.from_json(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7),
                                         components=(model.component_ids[attempt.component],)))
        assert attempt.result is not None, attempt.failure
        with pytest.warns(DomainWarning, match="temperature"):
            direct = eq.solve_equilibrium(pure, eq.Problem(
                T=364.2, P=eq.Free(1e5), feed=eq.Amounts({pure.component_ids[0]: 1.}),
                phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.))]))
        assert direct.success, direct.message
        assert attempt.result.pressure == pytest.approx(direct.pressure, rel=REL)
    # A separate material balance pins 10% vapor and solves the liquid split.
    with pytest.warns(DomainWarning, match="temperature"):
        triple = eq.solve_equilibrium(model, eq.Problem(
            T=364.2, P=eq.Free(98200.), feed=eq.Amounts({"water": .8, "isobutanol": .2}),
            phases=[eq.Phase("L1", kind="liquid", composition_guess=[.65, .35]),
                    eq.Phase("L2", kind="liquid", composition_guess=[.975, .025]),
                    eq.Phase("V", kind="vapor", composition_guess=[.73, .27], amount=eq.Pinned(.1))]))
    assert triple.success, triple.message
    for kind in (eq.SpecialPoint.ThreePhase, eq.SpecialPoint.Heteroazeotrope):
        point = next(a.result for a in section.points if a.kind == kind)
        assert point is not None and point.success
        if kind == eq.SpecialPoint.ThreePhase:
            check_replay(model, point)
        assert point.pressure == pytest.approx(triple.pressure, rel=REL)
        assert point.mole_fractions == pytest.approx(triple.mole_fractions, rel=REL, abs=ABS)


def test_ternary_tie_lines_from_discovery() -> None:
    model = packet(True)
    # Search the declared feed and all three binary edges before tracing.
    options = eq.DiagramOptions(feeds=[[.8, .02, .18]], max_searches=4, max_branches=4)
    options.line.arc.initial_axis = "lever:1"
    options.line.arc.max_steps = 6
    with pytest.warns(DomainWarning, match="temperature"):
        section = eq.ternary_phase_diagram(model, T=364., P=1e5, options=options)
    check_ties(section, 3)
    traces = [b.trace for b in section.branches if b.trace and b.trace.states]
    assert traces
    for trace in traces:
        assert trace.domain_violations
        assert {v.row for v in trace.domain_violations} == set(range(len(trace.states)))
    check_replay(model, traces[-1].states[-1])
    assert section.searches[0].feed == options.feeds[0] and section.searches[0].work.attempts > 0


def test_fixed_pressure_three_phase_line() -> None:
    model = packet(True)
    # As in the native ternary reference, start the locus at a solved three-phase flash.
    with pytest.warns(DomainWarning, match="temperature"):
        flash = eq.solve_equilibrium(model, eq.Problem(
            T=364.2, P=1e5, feed=eq.Amounts({"water": .8, "ethanol": .02, "isobutanol": .18}),
            phases=[eq.Phase("L1", kind="liquid", composition_guess=[.98, .01, .01]),
                    eq.Phase("L2", kind="liquid", composition_guess=[.5, .03, .47]),
                    eq.Phase("V", kind="vapor", composition_guess=[.713829, .039282, .246889])]))
    assert flash.success, flash.message
    seed = eq.DiagramSeed(364.2, 1e5, [
        eq.PhaseSeed(kind, flash.phase_mole_fractions(i), flash.molar_densities[i])
        for i, kind in enumerate(("liquid", "liquid", "vapor"))])
    with pytest.warns(DomainWarning, match="temperature"):
        line = eq.three_phase_line(model, seed, P=1e5, options=eq.LineOptions(target=("temperature", 364.21)))
    check_line(line, 3)
    assert all(s.pressure == pytest.approx(1e5, rel=REL) for s in line.states)
    assert line.states[-1].temperature == pytest.approx(364.21, rel=REL)


@pytest.mark.parametrize("side", [eq.EndpointSide.Upper, eq.EndpointSide.Lower])
def test_free_binary_three_phase_line_and_endpoint(side: eq.EndpointSide) -> None:
    if side == eq.EndpointSide.Upper:
        model = packet()
        seed = eq.DiagramSeed(415.642, 511340., [
            phase("liquid", .87383, 33672.), phase("liquid", .8832, 34583.), phase("vapor", .7523, 157.)])
        target, critical_phase = 415.68, phase("liquid", .87858, 34174.)
    else:
        # Native critical_loci::both_endpoints manufactured reciprocal-temperature
        # interaction. This lower endpoint is not a packet-7 prediction.
        data = json.loads(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7).read_text())
        pair = next(p for p in data["pairs"] if {p["component_id_a"], p["component_id_b"]} == {"water", "isobutanol"})
        pair["coefficients"].append({
            "identity": "manufactured/slope", "family": "k_ij_reciprocal_temperature_slope",
            "value": {"magnitude": -200., "unit": "kelvin"},
            "reference_temperature": {"magnitude": 416., "unit": "kelvin"}})
        model = Mixture(Parameters.from_mapping(data, components=("water", "isobutanol")))
        seed = eq.DiagramSeed(416.165, 519029., [
            phase("liquid", .87082, 33370.), phase("liquid", .88609, 34854.), phase("vapor", .7523, 157.)])
        target, critical_phase = 416.13, phase("liquid", .878615, 34142.)
    options = eq.LineOptions(target=("temperature", target))
    options.arc.sign = 1. if target > seed.temperature else -1.
    with pytest.warns(DomainWarning, match="temperature"):
        line = eq.three_phase_line(model, seed, options=options)
    check_line(line, 3)
    near = line.states[-1]
    assert near.temperature is not None and near.pressure is not None
    critical = eq.CriticalSeed(eq.DiagramSeed(near.temperature, near.pressure, [
        critical_phase, phase("vapor", .7523, 157.)]))
    with pytest.warns(DomainWarning, match="temperature"):
        endpoint = eq.critical_endpoint(model, critical, ["liquid", "liquid"],
                                        adjacent=[eq.AdjacentTemperature(near.temperature)])
    assert isinstance(endpoint, eq.CriticalEndpointResult) and endpoint.result.success, endpoint.result.message
    assert endpoint.result.declaration is None and endpoint.result.attempts and endpoint.domain_violations
    assert endpoint.pair == [eq.PhaseKind.Liquid] * 2 and endpoint.spectator == eq.PhaseKind.Vapor
    assert endpoint.side == side and endpoint.adjacent[0].kelvin == near.temperature


def test_line_converts_bounds_even_with_natural_continuation_defaults() -> None:
    quantity = pytest.importorskip("pint").get_application_registry().Quantity
    options = eq.LineOptions(target=("temperature", 344.15))
    options.arc.parameterization = "natural"
    options.arc.pressure_bounds = (quantity(.1, "bar"), quantity(2., "bar"))
    line = eq.azeotrope_line(gross(), azeotrope(343.15, 73378.), options=options)
    assert line.success and line.states[-1].temperature == pytest.approx(344.15, rel=REL)


def test_azeotrope_line_preserves_equal_composition() -> None:
    model = gross()
    line = eq.azeotrope_line(model, azeotrope(343.15, 73378.), options=eq.LineOptions(target=("temperature", 344.15)))
    check_line(line, 2)
    for state in line.states:
        assert state.phase_mole_fractions(0) == pytest.approx(state.phase_mole_fractions(1), rel=REL, abs=ABS)
        check_line_replay(model, state)


def test_bounded_global_diagram_connects_pure_critical_points() -> None:
    options = eq.DiagramOptions(max_searches=3, max_branches=6)
    options.line.arc.max_steps = 1000
    options.line.arc.maximum_step = .2
    options.line.arc.temperature_bounds = (150., 350.)
    options.line.arc.pressure_bounds = (1e4, 1e7)
    with pytest.warns(DomainWarning, match="methane-fit-range"):
        result = eq.global_phase_diagram(mixture(), temperatures=[200.], options=options)
    assert result.domain_violations and result.work.attempts > 0
    assert len(result.pure) == 2 and all(p is not None and p.success for p in result.pure)
    assert {a.component for a in result.lifts if a.result is not None and a.result.success} == {0, 1}
    assert result.sections and result.lines and not result.endpoints
    assert isinstance(result.graph, eq.Connectivity) and not result.graph.sides
    assert any(edge.source.kind == edge.to.kind == "Pure" and edge.source.index != edge.to.index
               and result.lines[edge.trace].states for edge in result.graph.edges)
    assert eq.PhaseDiagramType.TypeI in result.classification.compatible
    assert result.classification.undetermined and result.classification.unique is None


def test_zero_search_budget_cannot_identify_a_type() -> None:
    result = eq.global_phase_diagram(mixture(), temperatures=[200.], options=eq.DiagramOptions(max_searches=0))
    assert result.graph.exhausted == "Searches" and result.work.attempts == 0
    assert result.classification.undetermined and result.classification.unique is None


def test_refuse_unsupported_diagram_sections() -> None:
    binary, ternary = mixture(), packet(True)
    with pytest.raises(ParameterError, match="at most one"):
        eq.three_phase_line(binary, eq.DiagramSeed(200., 1e5, []), T=200., P=1e5)
    with pytest.raises(ParameterError, match="exactly 2"):
        eq.binary_phase_diagram(ternary, T=300.)
    with pytest.raises(ParameterError, match="exactly 2"):
        eq.global_phase_diagram(ternary)
    with pytest.raises(ParameterError, match="exactly 3"):
        eq.ternary_phase_diagram(binary, T=200., P=1e5)
    with pytest.raises(ParameterError, match="exactly one"):
        eq.binary_phase_diagram(binary)
    with pytest.raises(ParameterError, match="exactly one"):
        eq.binary_phase_diagram(binary, T=200., P=1e5)
    charged = Mixture(Parameters.from_json(parameters_json("held-2014-strategy2", 1),
                                            components=("water", "sodium-cation")))
    with pytest.raises(ValueError, match="uncharged"):
        eq.binary_phase_diagram(charged, T=300.)
