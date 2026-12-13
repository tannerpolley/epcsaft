"""ALG-DENSITY: finite crossings, slope zeros and dilute ethane limits."""
import math

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, Mixture, ParameterError, Pure, _core, equilibrium, tolerances, trace
from epcsaft.equilibrium import (
    Amounts,
    Free,
    NeutralReference,
    Phase,
    Pinned,
    Problem,
    Reaction,
    ReactionLogPolynomial,
    ReactionReference,
    ReferenceSourceBasis,
    SpeciesReference,
    solve_equilibrium,
)

from tests.native_inputs import ETHANE, parameters


def _dense_nodes(model: Mixture, T: float, x: list[float], step: float) -> list[float]:
    coefficient = model._model.packing_fraction_coefficient(T, x)
    return [1e-3, *(i * step / coefficient for i in range(1, round(0.7395 / step) + 1))]


@pytest.mark.parametrize(("species", "T", "P", "roots", "upward_fold"), [
    ((282.553, 7.9849, 3.9869, 257.75), 170.0, 139e6, [3551.555489, 4587.172793, 4640.601193], 0.7335566),
    ((16.0, 64.0, 3.8, 200.0), 150.0, 160e6, [543.177660, 625.388462, 667.105900], 0.7159859),
    ((16.0, 8.0, 3.8, 200.0), 130.0, 59104285.11875906, [3903.763511, 5345.210029, 5355.899650], 0.7379780),
])
def test_screened_pure_crossings(
    species: tuple[float, float, float, float], T: float, P: float, roots: list[float], upward_fold: float,
) -> None:
    model = Pure(parameters((species,)))
    for step in (0.0005, 0.00025):
        d = model.density_diagnostics(T, P, nodes=_dense_nodes(model, T, [1.0], step))
        assert d.spinodal_sentinel == "secondary_pair_resolved"
        assert [r.molar_density for r in d.pressure_roots] == pytest.approx(roots, rel=0, abs=0.0005)
        assert [r.mechanical_sign for r in d.pressure_roots] == [1, -1, 1]
        assert [r.physical_branch for r in d.pressure_roots] == ["eligible", "mechanically_unstable", "screened_secondary"]
        assert d.spinodals[d.loop_pairs[-1].upward_fold].packing_fraction == pytest.approx(upward_fold, rel=0, abs=5e-8)
    with trace(diagnostics=True) as retained:
        state = model.state(T, P=P, phase="liquid")
    assert state.molar_density == pytest.approx(roots[0], rel=0, abs=0.0005)
    closure = state.density_pressure_closure
    assert state.stable_root_count == 1 and closure is not None and closure.requested_tolerance_met
    assert "density_secondary_folds" in [e.name for e in retained.events]
    assert "density_full_enumeration" not in [e.name for e in retained.events]


def test_only_outer_liquid_root_is_refused_when_the_primary_fold_is_marginal() -> None:
    model = Pure(parameters(((142.0, 4.6627, 3.8384, 243.87),)))
    T, P = 157.0, 496087561.1180396
    d = model.density_diagnostics(T, P, nodes=_dense_nodes(model, T, [1.0], 0.00025))
    root, = d.pressure_roots
    assert root.molar_density == pytest.approx(8737.549, abs=0.0005)
    assert root.pressure_density_derivative > 77000.0
    assert root.physical_branch == "screened_secondary"
    with pytest.raises(_core.DensityStructureError, match="no admitted stable density root"):
        model.state(T, P=P, phase="liquid")


def test_cold_density_keeps_primary_crossing_near_secondary_fold() -> None:
    model = Pure(parameters(((16.0, 32.0, 3.8, 200.0),)))
    T, P = 150.0, 198915522.25954986
    d = model.density_diagnostics(T, P, nodes=_dense_nodes(model, T, [1.0], 0.00025))
    assert d.pressure_roots[-1].molar_density == pytest.approx(1291.620303, abs=0.0005)
    assert d.pressure_roots[-1].physical_branch == "screened_secondary"
    for phase in ("vapor", "liquid", None):
        state = model.state(T, P=P, phase=phase)
        assert state.molar_density == pytest.approx(1107.211, abs=0.0005)
        assert state.stable_root_count == 1
        assert state.pressure_density_derivative > 0.0


@pytest.mark.parametrize("phase", [None, "vapor", "liquid"])
def test_cold_density_excludes_a_marginal_maximum(phase: str | None) -> None:
    model = Pure(parameters(((16.0, 64.0, 3.8, 200.0),)))
    with pytest.raises(_core.EosError, match=r"stable=0|count 0"):
        model.state(150.0, P=197192485.5527284, phase=phase)


def test_cold_ethane_liquid_continues_through_the_vapor_fold() -> None:
    model = Pure(parameters((ETHANE,)))
    T, P = 308.8, 5148253.288545
    for offset, density, count in ((-0.01, 6910.920161, 2), (0.0, 6910.921034, 1), (0.01, 6910.921906, 1)):
        liquid = model.state(T, P=P + offset, phase="liquid")
        assert liquid.molar_density == pytest.approx(density, abs=0.0005)
        assert liquid.stable_root_count == count
    vapor = model.state(T, P=P - 0.01, phase="vapor")
    assert vapor.molar_density == pytest.approx(6133.955196, abs=0.0005)
    fallback = model.state(T, P=P, phase="vapor")
    assert fallback.molar_density == pytest.approx(6910.921034, abs=0.0005)
    assert fallback.returned_density_branch == _core.DensityBranch.Liquid


def test_only_screened_crossing_keeps_raw_closure_evidence() -> None:
    model = Pure(parameters(((16.0, 32.0, 3.8, 200.0),)))
    T = 150.0
    nodes = _dense_nodes(model, T, [1.0], 0.00025)
    for P, density in ((232472345.87134045, 1331.3319494963323), (243.5e6, 1336.179), (247e6, 1337.546)):
        d = model.density_diagnostics(T, P, nodes=nodes)
        root, = d.pressure_roots
        assert root.molar_density == pytest.approx(density, rel=0, abs=0.0005)
        assert root.physical_branch == "screened_secondary"
        assert model.state(T, rho=root.molar_density).pressure == pytest.approx(P, rel=1e-12)
        for phase in ("vapor", "liquid"):
            with pytest.raises(_core.DensityStructureError, match="no admitted stable density root"):
                model.state(T, P=P, phase=phase)


def test_exact_scan_node_and_adjacent_pressure_bracket_share_one_crossing() -> None:
    component = (16.0, 8.0, 3.8, 200.0)
    pure = Pure(parameters((component,)))
    T, P = 130.0, 88620473.28910618
    for phase in (None, "vapor", "liquid"):
        state = pure.state(T, P=P, phase=phase)
        assert state.stable_root_count == 1
        assert state.molar_density == pytest.approx(4000.311, abs=0.0005)

    model = Mixture(parameters((ETHANE, component), [("k_ij", (0, 1), 0.0)]))

    def reference(pressure: float, label: SpeciesReference) -> Problem:
        return Problem(T=T, P=pressure, feed=Amounts({"s0": 2.0, "s1": 0.2}), phases=[Phase("L", kind="liquid")],
            neutral_reference=NeutralReference(solvent="s0", solute_molality_ratios={"s1": 1.0},
                standard_molality_mol_per_kg=1.0, species_reference={"s1": label}),
            reactions=[Reaction({"s0": -2.0, "s1": 1.0},
                correlation=ReactionLogPolynomial(0.0, 0.0, 0.0, 0.0, T, 120.0, 150.0, "reference-probe"),
                reference=ReactionReference(ReferenceSourceBasis.RawMoleFractionInfiniteDilution))])

    with pytest.raises(ParameterError, match="pure reference species 1: vapor branch not"):
        solve_equilibrium(model, reference(P, SpeciesReference.PureGas))
    # The higher pressure places the sole root between two loops. It remains
    # usable as a homogeneous phase while neither strict reference is admitted.
    pressure = 203636313.10222325
    neutral = solve_equilibrium(pure, Problem(T=T, P=pressure, feed=Amounts({"s0": 1.0}),
                                             phases=[Phase("L", kind="liquid")]))
    assert neutral.success and neutral.molar_densities == pytest.approx([4429.264], rel=0, abs=0.0005)
    for label in (SpeciesReference.PureGas, SpeciesReference.PureLiquid):
        with pytest.raises(ParameterError, match="pure reference species 1: (vapor|liquid) branch not"):
            solve_equilibrium(model, reference(pressure, label))


@pytest.mark.parametrize("route", ["properties", "declared", "driving-forces", "supplied", "grid"])
def test_charged_root_between_two_loops(route: str) -> None:
    _check_charged_density_side(130.0, 203636313.10222325, route)


def test_charged_outer_liquid_remains_admitted() -> None:
    _check_charged_density_side(604.0, 1.2e6, "supplied")


def test_log_scan_keeps_both_loop_witnesses() -> None:
    # The structured search fails at this tolerance, so the log scan returns the sole root. Its samples at
    # 49.150 and 9208.444 mol/m3 have negative slopes on either side.
    model, T, P, x = _charged_density_model(4.663, {"DENSITY_ROOT_RESIDUAL": 1e-14}), 120.0, 5e6, [0.998, 0.001, 0.001]
    for phase in ("liquid", "vapor", None):
        root = model.state(T, P=P, x=x, phase=phase)
        assert root.molar_density == pytest.approx(6290.665, rel=0, abs=0.0005)
        assert (root.stable_root_count, root.returned_density_branch) == (1, _core.DensityBranch.Unspecified)
    result = solve_equilibrium(model, Problem(T=T, P=P, feed=Amounts(dict(zip(("s0", "s1", "s2"), x))),
                                              phases=[Phase("L", kind="liquid")]))
    assert not result.success and "liquid branch not admitted" in result.message


def _charged_density_model(
    segments: float = 8.0, solver_options: dict[str, float] | None = None, *, solvent_site_pair: bool = False,
) -> Mixture:
    species = ((16.0, segments, 3.8, 200.0), (22.98977, 1.0, 2.8232, 230.0), (35.4527, 1.0, 2.756, 170.0))
    diameters = [(name, (i,), value, "angstrom") for i, diameter, born in ((1, 2.484416, 3.445), (2, 2.42528, 4.1))
                 for name, value in (("packing_diameter", diameter), ("debye_huckel_diameter", diameter), ("born_diameter", born))]
    extra = [
        ("relative_permittivity", (0,), 78.09, "dimensionless"),
        ("ionic_region_relative_permittivity", (), 8.0, "dimensionless"),
        ("born_c_shell", (), 0.0, "dimensionless"),
        ("born_c_dielectric", (), 0.0, "dimensionless"),
        ("ion_suppression_coefficient", (), 7.01, "dimensionless"),
        *(("solvation_factor", (i,), value, "dimensionless") for i, value in enumerate((1.5, 1.0, 1.0))),
        *diameters,
    ]
    pairs = [("k_ij", ij, 0.0) for ij in ((0, 1), (0, 2), (1, 2))]
    if solvent_site_pair:
        pairs.extend([("association_energy_over_k", (0, 1), 1.0), ("association_volume", (0, 1), 0.01)])
    return Mixture(parameters(species, pairs, sites=((0, 0), (1, 1)) if solvent_site_pair else ((), ()),
                              charges=(0, 1, -1), extra=extra,
                              choices=("born", "exclude-same-sign-ion-pairs", "ion-fraction-suppression")),
                   solver_options=solver_options)


def _check_charged_density_side(T: float, P: float, route: str) -> None:
    model = _charged_density_model()
    x = [0.998, 0.001, 0.001]
    root = model.state(T, P=P, x=x, phase="liquid")
    between = T == 130.0
    assert root.molar_density == pytest.approx(4436.405 if between else 1172.3203, rel=0, abs=0.0005)
    assert root.stable_root_count == (1 if between else 2)
    assert root.pressure_density_derivative > 0
    if route == "properties":
        assert all(model.state(T, rho=rho, x=x).pressure_density_derivative < 0 for rho in (2755.0, 5200.0))
        action = model.pressure_actions(T, P, x=x, phase="liquid", observables=[], directions=[])
        assert action.molar_density == root.molar_density
        assert (root.returned_density_branch, action.diagnostics.returned_branch) == (_core.DensityBranch.Unspecified,) * 2
        return
    if route == "declared":
        result = solve_equilibrium(model, Problem(T=T, P=P, feed=Amounts(dict(zip(("s0", "s1", "s2"), x))),
                                                  phases=[Phase("L", kind="liquid")]))
        assert not result.success and "liquid branch not admitted" in result.message
        return
    if route == "driving-forces":
        salt = {"s1": 1., "s2": 1.}
        phase = equilibrium.PhaseSnapshot(T=T, P=P, x=x, kind="liquid")
        other = equilibrium.PhaseSnapshot(T=T, P=P, x=(0.4, 0.3, 0.3), kind="liquid")
        law = Reaction({"s0": -1., **salt}, equilibrium_constant=1)
        reaction = equilibrium.reaction_affinity(model, phase, law, conserved_rows=[{"s0": 1, "s1": 1}])
        transfer = equilibrium.phase_transfer_driving_force(model, other, phase, salt)
        for force in (reaction, transfer):
            assert force.status == equilibrium.DrivingForceStatus.PhaseUnavailable and "condensed domain" in force.cause
            assert force.affinity_j_per_mol is None and force.affinity_over_rt is None
        factor = model.thermodynamic_factor(T, P, x=x, phase="liquid", amount_mol=2,
                                             dependent=["s0", "s2"], neutral_combinations=[salt])
        assert factor.row_status == [[_core.PropertyActionStatus.DensityUnavailable]] * 3
        assert factor.neutral_status == [[_core.PropertyActionStatus.DensityUnavailable]]
        assert factor.neutral_actions == [[None]]
        return

    # Freeze the tangent plane at an admitted salt-rich liquid.
    declaration = Problem(T=T, P=P, feed=Amounts({"s0": 0.4, "s1": 0.3, "s2": 0.3}),
                          phases=[Phase("L", kind="liquid")])
    central = solve_equilibrium(model, declaration)
    assert central.success, central.message
    compiled = equilibrium.compile_problem(model, declaration)
    spec = declaration._native(model).phases[0]
    spec.support = [0, 1, 2]
    if route == "grid":
        grid = equilibrium.stability_grid(compiled, central, [spec], 500, trial_budget=2)
        trial, = (node for node in grid.raw.trials if math.isclose(node.composition[1], x[1], rel_tol=1e-10))
        assert trial.seed == "grid"
        assert trial.message == "stability density branch unresolved"
    else:
        spec.composition_guess = x
        spec.packing_guess = model._model.packing_fraction_coefficient(T, x) * root.molar_density
        options = equilibrium.StabilityOptions()
        options.evaluate_supplied_trials, options.trials = True, [spec]
        trial, = equilibrium.stability_test(compiled, central, options).trials
        if not between:
            assert root.returned_density_branch == _core.DensityBranch.Liquid
            assert trial.evidence == "evaluated"
            assert trial.quantities["tpd_over_rt"] == pytest.approx(2.363752, rel=0, abs=0.0000005)
            return
        assert "charged trial outside the condensed domain" in trial.message
    assert trial.evidence == "unresolved" and "tpd_over_rt" not in trial.quantities


def test_charged_dense_loop_preserves_raw_crossings_and_refuses_secondary_anchor() -> None:
    model, T, x = _charged_density_model(), 140.0, [0.998, 0.001, 0.001]
    for P, expected in ((1e6, [3639.040248]), (344e6, [4855.719877, 5024.899812, 5187.112786])):
        d = model.density_diagnostics(T, P, x=x, nodes=_dense_nodes(model, T, x, 0.00025))
        assert [r.molar_density for r in d.pressure_roots] == pytest.approx(expected, rel=0, abs=0.0005)
        assert [r.mechanical_sign for r in d.pressure_roots] == ([1] if P == 1e6 else [1, -1, 1])
        assert [pair.kind for pair in d.loop_pairs] == ["primary", "secondary"]
        down, up = (d.spinodals[i] for i in d.high_density_spinodals)
        for f, eta, pressure, signs in (
            (down, 0.6779660, 345528109, (1, -1)), (up, 0.7042113, 342086238, (-1, 1)),
        ):
            assert f.packing_fraction == pytest.approx(eta, rel=0, abs=5e-8)
            assert f.pressure == pytest.approx(pressure, rel=0, abs=0.5)
            assert abs(f.residual) <= 1e-10
            assert f.upper - f.lower <= 1e-9 and math.log(f.upper / f.lower) <= 1e-14
            assert (f.slope_sign_below, f.slope_sign_above) == signs
        with trace(diagnostics=True) as retained:
            cold = model.state(T, P=P, x=x, phase="liquid")
        assert cold.molar_density == pytest.approx(expected[0], rel=0, abs=0.0005)
        assert cold.stable_root_count == 1 and cold.returned_density_branch == _core.DensityBranch.Unspecified
        closure = cold.density_pressure_closure
        assert closure is not None and closure.requested_tolerance_met
        assert "density_secondary_folds" in [e.name for e in retained.events]
        assert "density_full_enumeration" not in [e.name for e in retained.events]

    anchor = model.state(T, rho=5187.112786, x=x)
    with trace(diagnostics=True) as retained:
        with pytest.raises(_core.DensityStructureError, match="density anchor on screened secondary liquid branch"):
            model.state(T, P=344e6, x=x, phase="liquid", anchor=anchor)
    assert sum(s.name == "solve_density" for s in retained.spans) == 1
    declaration = Problem(T=T, P=1e6, feed=Amounts(dict(zip(model.component_ids, x))), phases=[Phase("L", kind="liquid")])
    strict = solve_equilibrium(model, declaration)
    assert not strict.success and "liquid branch not admitted" in strict.message


def test_dense_positive_slope_crossing_is_eligible_cold_and_anchored() -> None:
    model, T = Pure(parameters(((16.0, 1.0, 3.8, 200.0),))), 600.0
    anchor = model.state(T, rho=0.6 / model._model.packing_fraction_coefficient(T, [1.0]))
    assert anchor.molar_density == pytest.approx(39707.780593, rel=0, abs=0.0005)
    assert anchor.pressure_density_derivative == pytest.approx(821148.269, rel=0, abs=0.001)
    d = model.density_diagnostics(T, anchor.pressure, nodes=_dense_nodes(model, T, [1.0], 0.0005))
    assert len(d.pressure_roots) == 1 and not d.spinodals
    for start in (None, anchor):
        with trace(diagnostics=True) as retained:
            solved = model.state(T, P=anchor.pressure, phase="liquid", anchor=start)
        sentinel, = (e for e in retained.events if e.name == "density_spinodal_sentinel")
        assert 0 < sentinel.values[2] <= 12
        assert solved.molar_density == pytest.approx(anchor.molar_density, rel=0, abs=0.0005)
        closure = solved.density_pressure_closure
        assert solved.pressure_density_derivative > 0 and closure is not None and closure.requested_tolerance_met


def test_density_closes_in_a_neighbouring_floating_point_bracket() -> None:
    model = Pure(parameters(((16.0, 32.0, 3.8, 200.0),)))
    for pressure, density in ((215e6, 1129.897831), (222e6, 1142.838985)):
        for phase in ("vapor", "liquid"):
            state = model.state(150.0, P=pressure, phase=phase)
            assert state.stable_root_count == 1
            assert state.molar_density == pytest.approx(density, abs=0.0005)
            assert state.pressure_density_derivative > 0.0
            convergence = state.density_convergence
            assert convergence is not None and convergence.stop == _core.Stop.converged
            lower = model.state(150.0, rho=state.molar_density - 1e-7)
            upper = model.state(150.0, rho=state.molar_density + 1e-7)
            assert lower.pressure < pressure < upper.pressure
            action = model.pressure_actions(
                150.0, pressure, phase=phase, anchor=state, observables=[],
                directions=[_core.PressureActionDirection(0.0, 1.0, [0.0])],
            )
            assert action.density_status == _core.PropertyActionStatus.Available
            assert action.molar_density == pytest.approx(density, abs=0.0005)
            assert action.density_action == pytest.approx([1.0 / state.pressure_density_derivative], rel=1e-6)


def test_cold_density_closes_a_signed_adjacent_bracket_at_roundoff() -> None:
    model = Pure(parameters(((16.0, 48.0, 3.8, 200.0),)))
    T, P = 150.0, 208541290.3646041
    d = model.density_diagnostics(T, P, nodes=_dense_nodes(model, T, [1.0], 0.00025))
    assert d.pressure_roots[-1].molar_density == pytest.approx(895.399543, abs=0.0005)
    assert d.pressure_roots[-1].physical_branch == "screened_secondary"
    for phase in ("vapor", "liquid"):
        state = model.state(T, P=P, phase=phase)
        assert state.molar_density == pytest.approx(782.594, abs=0.0005)
        assert state.stable_root_count == 1
        assert state.pressure_density_derivative > 0.0
        convergence = state.density_convergence
        assert convergence is not None and convergence.stop == _core.Stop.converged

    reference = _core.solvent_reference(model._model, T, P, [1.0])
    assert reference.solvent_status == _core.PropertyActionStatus.DensityUnavailable
    assert "liquid branch not admitted" in reference.solvent_cause


def test_density_handoff_refuses_an_ethane_root_across_the_liquid_fold() -> None:
    model = Pure(parameters((ETHANE,)), solver_options={"DENSITY_ROOT_RESIDUAL": 1e-17})
    temperature = 308.955
    anchor = model.state(temperature, P=5163013.696154725, phase="liquid", derived_properties=False)
    assert anchor.molar_density == pytest.approx(6415.917, abs=0.0005)
    # The target is below the liquid minimum. An unstable interval separates the anchor from the rising vapor root.
    assert model.state(temperature, rho=6390.0, derived_properties=False).pressure_density_derivative < 0.0
    action = model.pressure_actions(
        temperature, 5163013.558658325, phase="liquid", anchor=anchor, observables=[],
        directions=[_core.PressureActionDirection(0.0, 1.0, [0.0])],
    )
    assert action.density_status == _core.PropertyActionStatus.DensityUnavailable
    assert action.density_convergence is not None
    assert action.density_convergence.stop == _core.Stop.infeasible


def test_unstable_ethane_anchor_continues_to_the_requested_side_only() -> None:
    model = Pure(parameters((ETHANE,)))

    def action(temperature: float, pressure: float, phase: str, density: float) -> _core.PropertyActionBatch:
        anchor = model.state(temperature, rho=density, derived_properties=False)
        assert anchor.pressure_density_derivative < 0.0
        return model.pressure_actions(temperature, pressure, phase=phase, anchor=anchor, observables=[],
                                      directions=[_core.PressureActionDirection(0.0, 1.0, [0.0])])

    # A 0.4 mK step leaves the vapor anchor just inside the loop; its vapor root is below it.
    vapor = action(308.955, 5163013.447766992, "vapor", 6380.98376317394)
    assert vapor.molar_density == pytest.approx(6357.726, rel=0, abs=0.0005)
    # The sole root lies below this anchor, so a liquid request must not return it.
    refused = action(308.955, 5163013.5706333, "liquid", 6402.896643607954)
    assert refused.density_status == _core.PropertyActionStatus.DensityUnavailable
    assert refused.density_convergence is not None
    assert refused.density_convergence.stop == _core.Stop.infeasible
    assert "unstable witness" in refused.density_message
    # A 0.04 mK step leaves a liquid anchor just inside the loop; its liquid root is above it.
    liquid = action(308.95545, 5163058.407251953, "liquid", 6393.952919)
    assert liquid.molar_density == pytest.approx(6402.809, rel=0, abs=0.0005)


def test_pressure_action_difference_names_the_cause_of_a_refused_neighbor() -> None:
    # The lower-pressure neighbor of this ethane liquid lies across the loop.
    checks = Pure(parameters((ETHANE,))).pressure_action_difference(
        308.955, 5163013.696154725, phase="liquid", observables=[_core.PropertyObservable.ResidualEnthalpy],
        direction=_core.PressureActionDirection(0.0, 1.0, [0.0]), step=0.1374964, tau=1e-8, kappa=10.0,
    )
    assert checks
    for check in checks:
        assert check.status == "neighbor_unavailable"
        assert "unstable witness" in check.cause


def test_expanded_scan_does_not_admit_charged_trial_between_loops() -> None:
    species = ((16.0, 3.5, 3.8, 200.0), (22.98977, 1.0, 2.8232, 230.0), (35.4527, 1.0, 2.756, 170.0))
    diameters = [(name, (i,), value, "angstrom") for i, diameter, born in ((1, 2.484416, 3.445), (2, 2.42528, 4.1))
                 for name, value in (("packing_diameter", diameter), ("debye_huckel_diameter", diameter), ("born_diameter", born))]
    extra = [
        ("relative_permittivity", (0,), 78.09, "dimensionless"),
        ("ionic_region_relative_permittivity", (), 8.0, "dimensionless"),
        ("born_c_shell", (), 0.0, "dimensionless"),
        ("born_c_dielectric", (), 0.0, "dimensionless"),
        ("ion_suppression_coefficient", (), 7.01, "dimensionless"),
        *(("solvation_factor", (i,), value, "dimensionless") for i, value in enumerate((1.5, 1.0, 1.0))),
        *diameters,
    ]
    model = Mixture(parameters(species, [("k_ij", ij, 0.0) for ij in ((0, 1), (0, 2), (1, 2))],
        charges=(0, 1, -1), extra=extra, choices=("born", "exclude-same-sign-ion-pairs", "ion-fraction-suppression")))
    T, P, x = 120.0, 145e6, [0.998, 0.001, 0.001]
    root = model.state(T, P=P, x=x, phase="liquid")
    assert root.stable_root_count == 1
    assert root.molar_density == pytest.approx(9087.920, abs=0.0005)
    assert root.returned_density_branch == _core.DensityBranch.Unspecified

    declaration = Problem(T=T, P=P, feed=Amounts({"s0": 0.4, "s1": 0.3, "s2": 0.3}),
                          phases=[Phase("L", kind="liquid")])
    central = solve_equilibrium(model, declaration)
    assert central.success, central.message
    spec = declaration._native(model).phases[0]
    spec.support, spec.composition_guess = [0, 1, 2], x
    spec.packing_guess = model._model.packing_fraction_coefficient(T, x) * root.molar_density
    options = equilibrium.StabilityOptions()
    options.evaluate_supplied_trials, options.trials = True, [spec]
    trial, = equilibrium.stability_test(equilibrium.compile_problem(model, declaration), central, options).trials
    assert trial.evidence == "unresolved" and "tpd_over_rt" not in trial.quantities
    assert "charged trial outside the condensed domain" in trial.message


def test_density_crossings_and_finite_domain() -> None:
    model = Pure(parameters((ETHANE,)))
    T, P = 200.0, 217800.69494692178
    cap = model.molar_density_upper_bound(T)
    nodes = [math.exp(math.log(1e-3) + k / 512 * math.log(cap * .999 / 1e-3)) for k in range(513)]
    # #976: the default grid and budgets are those this call used to state; the finite domain stays explicit.
    diagnostic = model.density_diagnostics(T, P, finite_anchor=1e-3, finite_upper=2 * cap)
    expected = (138.1005458522085, 3218.7215247759887, 17541.25129083695)
    assert len(diagnostic.pressure_roots) == 3
    for root, reference in zip(diagnostic.pressure_roots, expected):
        assert abs(root.molar_density - reference) <= 1e-9
        assert root.stop == 'exact_numerical_zero' or math.log(root.upper / root.lower) <= 1e-14
    assert [root.pressure_density_derivative > 0 for root in diagnostic.pressure_roots] == [True, False, True]
    assert len(diagnostic.spinodals) == 2
    assert max(abs(fold.residual) for fold in diagnostic.spinodals) <= 1e-10
    boundary = diagnostic.finite_domain
    assert boundary is not None
    # The close-packing refusal ends the finite domain at the cap, within the rounding of eta = rho * coefficient.
    assert boundary.lower < boundary.upper <= cap
    assert (cap - boundary.lower) / cap <= 1e-13
    errors = []
    for rho in (1e-6, 5e-7):
        state = model.state(T, rho=rho)
        errors.append((abs(state.pressure / (rho * R * T) - 1), abs(state.pressure_density_derivative / (R * T) - 1)))
    assert max(errors[0]) <= 1e-6
    assert all(fine < coarse for coarse, fine in zip(errors[0], errors[1]))
    partial = model.density_diagnostics(
        T, P, nodes=(100.0, 200.0), density_tolerance=1e-9, log_tolerance=1e-14,
        max_evaluations=4, max_seconds=60.0, adaptive=True,
        finite_upper=0.0, evaluation_order=_core.DerivativeOrder.PressureSlope,
    )
    assert len(partial.unresolved) == 1
    assert partial.unresolved[0].lower <= expected[0] <= partial.unresolved[0].upper
    assert partial.evaluations == 4
    for budget in (650, 780):
        retained = model.density_diagnostics(
            T, P, nodes=nodes, density_tolerance=1e-9, log_tolerance=1e-14,
            max_evaluations=budget, max_seconds=10.0, adaptive=True,
            finite_upper=0.0, evaluation_order=_core.DerivativeOrder.PressureSlope,
        )
        assert len(retained.pressure_roots) == 3
        assert all(abs(root.molar_density - reference) <= 1e-9
                   for root, reference in zip(retained.pressure_roots, expected))
    exact = model.density_diagnostics(
        T, model.state(T, rho=100.0).pressure, nodes=(50.0, 100.0, 200.0, 300.0),
        density_tolerance=1e-9, log_tolerance=1e-14, max_evaluations=3, max_seconds=10.0,
        adaptive=True, finite_upper=0.0, evaluation_order=_core.DerivativeOrder.PressureSlope,
    )
    assert [root.molar_density for root in exact.pressure_roots] == [100.0]
    slope_search = model.density_diagnostics(
        308.8, 1e7, nodes=(5000.0, 5500.0, 6000.0, 7000.0, 8000.0),
        density_tolerance=1e-9, log_tolerance=1e-14, max_evaluations=5, max_seconds=10.0,
        adaptive=True, finite_upper=0.0, evaluation_order=_core.DerivativeOrder.PressureSlope,
    )
    assert len(slope_search.unresolved) == 1
    bracket = slope_search.unresolved[0]
    assert abs(bracket.lower - 5500.0) <= 1e-9 and abs(bracket.upper - 7000.0) <= 1e-9
    assert bracket.cause == "density diagnostic budget exhausted"


def test_declared_liquid_stays_on_its_metastable_root_inside_the_loop() -> None:
    """#314: an Ipopt barrier on ln eta pushed the stationary liquid start across the spinodal."""
    model = Mixture(parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.0)]))  # identical species: pure ethane
    for P in (4.75e6, 4.6735e6):  # saturation 4.7802 MPa, liquid fold 4.673 MPa at 305 K
        result = solve_equilibrium(model, Problem(T=305.0, P=P, feed=Amounts({"s0": 1.0, "s1": 1.0}),
                                                  phases=[Phase("L", kind="liquid")]))
        assert result.success, result.message
        root = model.state(305.0, P=P, x=(0.5, 0.5), phase="liquid").molar_density
        assert math.isclose(result.molar_densities[0], root, rel_tol=1e-10, abs_tol=0.0), (P, root)


@pytest.mark.parametrize("P0", [1e5, 1e6, 2.02606e6, 3e6, 5e6, 6.75e6, 7e6])
@pytest.mark.parametrize(("T", "admitted"), [(265.95, True), (266.5, False)])
def test_near_critical_methane_ethane_bubble(T: float, P0: float, admitted: bool) -> None:
    """#479: cold starts reach the subcritical bubble point within the default recovery allowance."""
    model = Mixture(parameters(((16.043, 1.0, 3.7039, 150.03), ETHANE), [("k_ij", (0, 1), 0.0)]))
    result = solve_equilibrium(model, Problem(T=T, P=Free(P0), feed=Amounts({"s0": 0.5, "s1": 0.5}),
                                              phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))]))
    assert result.success is admitted, result.message
    if admitted:
        row_tolerance = next(row.value for row in tolerances() if row.name == "EQUILIBRIUM_ROW_RESIDUAL")
        assert result.temperature == T
        assert 0.0 <= result.convergence.residual <= row_tolerance
        liquid, vapor = result.molar_densities
        assert 0.0 < vapor < liquid < math.inf
        # Independent near-critical endpoint used by the native qualification comparison.
        assert (result.pressure, liquid, vapor) == pytest.approx(
            (6842279.877423526, 8676.452855644334, 8665.14633440396), rel=1e-7, abs=0)
        assert result.amounts[1] == 0.0 and result.packing_fractions[0] > result.packing_fractions[1]
    else:
        assert not result.amounts


@pytest.mark.parametrize("inverted", [False, True])
def test_cold_bubble_packing_order(inverted: bool) -> None:
    model = Mixture(parameters(((16.043, 1.0, 3.7039, 150.03), ETHANE), [("k_ij", (0, 1), 0.0)]))
    pressure = 4014465.3090632115 if inverted else 3e6
    guess = [0.20960898228932495, 0.790391017710675] if inverted else []
    problem = Problem(T=260.0, P=Free(pressure), feed=Amounts({"s0": 0.5, "s1": 0.5}),
                      phases=[Phase("L", kind="liquid", composition_guess=[0.5, 0.5] if inverted else []),
                              Phase("V", kind="vapor", amount=Pinned(0.0), composition_guess=guess)])
    result = solve_equilibrium(model, problem)
    assert result.success and result.requested_tolerance_met and result.amounts[1] == 0.0, result.message
    # Regular 260 K qualification point, with the declared liquid first.
    assert (result.pressure, *result.molar_densities) == pytest.approx(
        (6753518.165566054, 10555.74379085114, 7345.135760520324), rel=1e-7, abs=0)
    assert result.packing_fractions[0] > result.packing_fractions[1]
    if inverted:
        assert "recovered after: declared liquid" in result.message and "swapped phase labels" in result.message
        supplied = equilibrium.solve_equilibrium_starts(
            model, problem, [_core.EquilibriumStart(pressure=pressure)], _core.EquilibriumWorkLimits(attempts=1),
        ).results[0]
        assert supplied is not None and not supplied.success and not supplied.amounts
        assert "swapped phase labels" in supplied.message and "recovery:" not in supplied.message


def test_straight_path_continuation_preserves_step_bound() -> None:
    """#479: rounding snap near q = 1 must not jump past initial_step when 1 - q < minimum_step."""
    model = Mixture(parameters(((16.043, 1.0, 3.7039, 150.03), ETHANE), [("k_ij", (0, 1), 0.0)]))

    def make(temperature: float) -> Problem:
        return Problem(T=temperature, P=Free(2.0e6), feed=Amounts({"s0": 0.5, "s1": 0.5}),
                       phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))])

    options = equilibrium.Continuation(initial_step=0.27, minimum_step=0.25, max_steps=16, max_retries_per_step=4)
    trace = equilibrium.continue_equilibrium(model, make(180.0), make(181.0), options)
    assert trace.stop == equilibrium.ContinuationStop.reached_target, trace.message
    assert trace.path_values == pytest.approx([0.0, 0.27, 0.54, 0.81, 1.0], rel=0, abs=1e-12)


def test_declared_liquid_less_densely_packed_than_the_vapor_is_refused() -> None:
    """#599: methane/ethane at 266.5 K, above the z = 0.5 critical temperature, reaches the upper dew point with L and V swapped."""
    model = Mixture(parameters(((16.043, 1.0, 3.7039, 150.03), ETHANE), [("k_ij", (0, 1), 0.0)]))
    result = solve_equilibrium(model, Problem(T=266.5, P=Free(5.0e6), feed=Amounts({"s0": 0.5, "s1": 0.5}),
                                              phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0.0))]))
    assert not result.success
    assert result.message.startswith("declared liquid L (packing fraction 0.152977") and "declared vapor V (0.160234" in result.message
    assert "; recovery:" in result.message and not result.amounts


# Gross cold liquid rows and explicit packing starts retained in the #471 defect evidence.
_GROSS_PRESSURE_ROWS = [
    pytest.param((42.081, 1.9597, 3.5356, 207.19), 87.48019017432647, 0.0007837213701088095,
                 0.4989937427312438, 2.941832550675558e-11, id="propylene"),
    pytest.param((92.141, 2.8149, 3.7169, 285.69), 200.6339144215531, 1.1644664297394498,
                 0.46589679048775573, 3.1656329657607076e-08, id="toluene"),
    pytest.param((74.123, 2.9686, 3.5147, 220.09), 155.94294770206022, 0.4981536008213194,
                 0.46694442113347223, 1.553323096371583e-08, id="diethyl-ether"),
]


def _check_pressure_replay(
    model: Pure, T: float, density: float, closure: _core.DensityPressureClosure,
) -> None:
    replay = model.state(T, rho=density)
    assert replay.requested_pressure is None
    assert replay.density_convergence is None
    assert replay.density_pressure_closure is None
    assert replay.pressure == pytest.approx(closure.achieved_pressure_pa, rel=0, abs=4 * math.ulp(replay.pressure))
    assert replay.compressibility_factor == pytest.approx(replay.pressure / (density * R * T), rel=1e-15)


@pytest.mark.parametrize("species,T,P,eta_liquid,eta_vapor", _GROSS_PRESSURE_ROWS)
def test_gross_pressure_closure_and_replay(
    species: tuple[float, float, float, float], T: float, P: float, eta_liquid: float, eta_vapor: float,
) -> None:
    for reduced in (1e-8, 1e-14):
        model = Pure(parameters((species,)), solver_options={"DENSITY_ROOT_RESIDUAL": reduced})
        batch = model.states([T], P=P, phase="liquid")
        state = batch.rows[0]
        assert state is not None and state.pressure_density_derivative > 0
        assert state.density_pressure_closure is not None
        for endpoint in (state, model.state(T, P=P, phase="liquid", anchor=state)):
            closure = endpoint.density_pressure_closure
            convergence = endpoint.density_convergence
            assert closure is not None and convergence is not None
            assert endpoint.pressure == closure.achieved_pressure_pa
            assert endpoint.compressibility_factor == pytest.approx(endpoint.pressure / (endpoint.molar_density * R * T), rel=1e-15)
            assert closure.signed_residual_pa == endpoint.pressure - P
            _check_pressure_replay(model, T, endpoint.molar_density, closure)
            if closure.requested_tolerance_met:
                assert convergence.stop == _core.Stop.converged
                assert abs(closure.signed_residual_pa) <= min(reduced * endpoint.molar_density * R * T, 1e-7 * P)
            else:
                assert convergence.stop == _core.Stop.converged_to_floor
                witness = closure.witness
                assert witness is not None
                assert math.nextafter(witness.lower_density, math.inf) == witness.upper_density
                for density, gap in ((witness.lower_density, -witness.lower_residual_pa),
                                     (witness.upper_density, witness.upper_residual_pa)):
                    assert gap - witness.pressure_uncertainty_pa > min(reduced * density * R * T, 1e-7 * P)
        expected = _core.StateStatus.Available if state.density_pressure_closure.requested_tolerance_met else (
            _core.StateStatus.PressurePrecisionLimited)
        assert batch.status == [expected]
        action = model.pressure_actions(T, P, phase="liquid", observables=[],
                                        directions=[_core.PressureActionDirection(0.0, 1.0, [0.0])])
        assert action.density_pressure_closure is not None
        assert action.density_pressure_closure.achieved_pressure_pa == state.pressure
        assert (action.density_status == _core.PropertyActionStatus.Available) == (expected == _core.StateStatus.Available)

    model = Pure(parameters((species,)))
    problem = model.saturation(T)
    problem.row_tolerance = 1e-8
    sat: _core.EquilibriumResult | None
    for factor in (None, 1.0, 0.8):
        if factor is None:
            sat = equilibrium.solve_equilibrium(model, problem)
        else:
            start = _core.EquilibriumStart(pressure=factor * P, packing_fractions=[eta_liquid, factor * eta_vapor])
            sat = equilibrium.solve_equilibrium_starts(
                model, problem, [start], _core.EquilibriumWorkLimits(attempts=1),
            ).results[0]
        assert sat is not None and sat.success and sat.requested_tolerance_met
        assert len(sat.phase_pressures) == len(sat.phase_pressure_closures) == 2
        for density, pressure, closure in zip(sat.molar_densities, sat.phase_pressures, sat.phase_pressure_closures):
            assert closure.target_pressure_pa == sat.pressure
            assert pressure == closure.achieved_pressure_pa
            _check_pressure_replay(model, T, density, closure)
            if not closure.requested_tolerance_met:
                assert "pressure closure" in sat.message
                assert closure.witness is not None
                witness = closure.witness
                assert witness.lower_log_packing is not None and witness.upper_log_packing is not None
                assert math.nextafter(witness.lower_log_packing, math.inf) == witness.upper_log_packing


def test_low_pressure_closure_respects_tighter_caller_tolerance() -> None:
    T, density = 200.6339144215531, 10273.500914941198
    species = parameters(((92.141, 2.8149, 3.7169, 285.69),))
    reference = Pure(species)
    lo = reference.state(T, rho=density).pressure
    hi = reference.state(T, rho=math.nextafter(density, math.inf)).pressure
    target = lo + (hi - lo) / 4
    for tolerance in (1e-15, 1e-14):
        model = Pure(species, solver_options={"DENSITY_ROOT_RESIDUAL": tolerance})
        batch = model.states([T], P=target, phase="liquid")
        state = batch.rows[0]
        assert state is not None and state.molar_density == density
        closure = state.density_pressure_closure
        convergence = state.density_convergence
        assert closure is not None and convergence is not None
        assert closure.relative_residual <= 1e-7
        assert abs(closure.signed_residual_pa) > 1e-15 * density * R * T
        if tolerance == 1e-15:
            assert not closure.requested_tolerance_met
            assert convergence.stop == _core.Stop.converged_to_floor
            assert closure.witness is not None
            assert batch.status == [_core.StateStatus.PressurePrecisionLimited]
        else:
            assert closure.requested_tolerance_met
            assert convergence.stop == _core.Stop.converged
            assert batch.status == [_core.StateStatus.Available]
