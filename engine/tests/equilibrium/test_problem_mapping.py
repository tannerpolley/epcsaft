"""The same typed and mapped declarations reach the same native equations."""

from dataclasses import fields, replace
from math import log
from typing import Any

import pytest

from epcsaft import IdealShomate, Mixture, ParameterError, Pure, _core, equilibrium as eq
from tests.equilibrium.test_molar_targets import benzene as benzene
from tests.equilibrium.test_problem import mixture
from tests.native_inputs import (
    ETHANE, HALITE_LAW, HALITE_P, halite_calorics, halite_in_water, halite_water_record, held, parameters,
)

X = {"methane": 0.5, "ethane": 0.5}
L = {"name": "L", "kind": "liquid"}
V = {"name": "V", "kind": "vapor", "amount": {"status": "pinned", "value": 0.}}
BASE: dict[str, Any] = {"phases": [L], "T": 250., "P": 1e5, "feed": {"basis": "amounts", "values": X}}
TARGETS = {
    "enthalpy_j": "kJ", "entropy_j_per_k": "kJ/K", "internal_energy_j": "kJ", "volume_m3": "L",
    "enthalpy_j_per_mol": "kJ/mol", "entropy_j_per_mol_k": "kJ/(mol*K)",
    "internal_energy_j_per_mol": "kJ/mol", "volume_m3_per_mol": "L/mol",
}


def test_problem_field_coverage() -> None:
    # Independent of the reader and its unit table: a new field needs a parity case.
    assert {field.name for field in fields(eq.Problem)} == {
        *BASE, *TARGETS, "prescribed_liquid_composition", "reactions", "standard_gibbs_j_per_mol",
        "topology_declared", "row_tolerance", "neutral_reference", "critical", "spinodal",
        "envelope", "azeotrope", "solids", "titrants",
    }


@pytest.fixture(scope="module")
def qty() -> Any:
    return pytest.importorskip("pint").UnitRegistry().Quantity


def _same_rows(model: Mixture | Pure, typed: eq.Problem, mapped: eq.Problem) -> None:
    def rows(problem: eq.Problem) -> list[tuple[object, ...]]:
        return [(r.kind, r.phase, r.index, r.eqid) for r in eq.compile_problem(model, problem).rows]

    expected = rows(typed)
    assert expected and rows(mapped) == expected


@pytest.mark.parametrize("key", TARGETS)
def test_target_basis_and_units(benzene: Pure, key: str, qty: Any) -> None:
    expected = .002 if key.startswith("volume") else 2000.
    typed = eq.Problem(T=eq.Free(440.), P=3e6, feed=eq.Amounts({"benzene": 2.}), phases=[eq.Phase("L", kind="liquid")])
    setattr(typed, key, expected)
    mapped = eq.problem_from_mapping({
        "T": {"free": True, "guess": qty(166.85, "degC")}, "P": {"value": qty(30, "bar")},
        "feed": {"basis": "amounts", "values": {"benzene": qty(2000, "mmol")}},
        "phases": [L], key: qty(2, TARGETS[key]),
    })
    native = mapped._native(benzene)
    assert (native.temperature.value, native.pressure.value, native.feed.values) == (440., 3e6, [2.])
    assert getattr(native, key) == pytest.approx(expected, rel=1e-10, abs=0)
    _same_rows(benzene, typed, mapped)


@pytest.mark.parametrize("spinodal", [False, True])
def test_null_mode_seed(spinodal: bool, qty: Any) -> None:
    model = mixture()
    typed = eq.Problem(T=250., P=eq.Free(1e6), feed=eq.Amounts(X), phases=[eq.Phase("L", kind="liquid")])
    seed = {"density_guess_mol_per_m3": qty(4., "mol/L"), "mode_guess": qty([100., -100.], "%")}
    data = BASE | {"P": {"free": True, "guess": qty(10., "bar")}}
    expected: eq.CriticalDeclaration
    if spinodal:
        typed.spinodal = eq.SpinodalDeclaration()
        typed.spinodal.density_nodes = [100., 4000., 20000.]
        expected = typed.spinodal
        data["spinodal"] = seed | {"density_nodes": qty([.1, 4., 20.], "mol/L")}
    else:
        typed.T, typed.critical = eq.Free(250.), eq.CriticalDeclaration()
        expected = typed.critical
        data.update(T={"free": True, "guess": 250.}, critical=seed)
    expected.density_guess_mol_per_m3 = 4000.
    expected.mode_guess = [1., -1.]
    mapped = eq.problem_from_mapping(data)
    actual = mapped.spinodal if spinodal else mapped.critical
    assert actual is not None and actual.mode_guess == [1., -1.]
    assert actual.density_guess_mol_per_m3 == pytest.approx(4000., rel=1e-10, abs=0)
    if spinodal:
        assert mapped.spinodal is not None and mapped.spinodal.density_nodes == pytest.approx([100., 4000., 20000.], rel=1e-10, abs=0)
    _same_rows(model, typed, mapped)


def test_envelope_and_azeotrope() -> None:
    model = mixture()
    condition = eq.EnvelopeCondition()
    condition.kind, condition.target = eq.EnvelopeCoordinate.LogTemperature, log(180.)
    typed = eq.Problem(T=eq.Free(180.), P=eq.Free(1e5), feed=eq.MoleFractions(X), row_tolerance=1e-11,
                       phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor", amount=eq.Pinned(0.))],
                       envelope=condition)
    data = BASE | {"phases": [L, V], "feed": {"basis": "mole_fractions", "values": X}, "T": {"free": True, "guess": 180.},
                   "P": {"free": True, "guess": 1e5}, "row_tolerance": 1e-11}
    mapped = eq.problem_from_mapping(data | {"envelope": {"kind": "LogTemperature", "target": log(180.)}})
    _same_rows(model, typed, mapped)
    a, b = (eq.solve_equilibrium(model, p) for p in (typed, mapped))
    assert a.success and b.success and a.pressure == b.pressure and a.mole_fractions == b.mole_fractions
    ratio = eq.problem_from_mapping(data | {"envelope": {"kind": "LogK", "target": -.5, "component": 1}})
    assert ratio.envelope is not None and ratio.envelope.component == 1 and ratio.envelope.kind == eq.EnvelopeCoordinate.LogK
    _same_rows(model, replace(typed, T=200., envelope=None, azeotrope=True),
               eq.problem_from_mapping(data | {"T": 200., "azeotrope": True}))


def test_explicit_zero_envelope(qty: Any) -> None:
    record = {"kind": eq.EnvelopeCoordinate.LogK, "component": 0, "target": qty(0, "%")}
    condition = eq.problem_from_mapping(BASE | {"envelope": record}).envelope
    assert condition is not None and (condition.kind, condition.component, condition.target) == (record["kind"], 0, 0.)
    assert eq.problem_from_mapping(BASE | {"envelope": condition}).envelope is condition


def test_discovery_trials_and_topology(qty: Any) -> None:
    model = mixture()
    trial = eq.Phase("L", kind="liquid", support=["ethane", "methane"], packing_guess=.2, composition_guess=X)
    typed = eq.Problem(T=250., P=1e5, feed=eq.MassFractions(X), standard_gibbs_j_per_mol=[0., 1000.],
                       phases=eq.Discover(mode="fast-tested", declaration_budget=3, trial_budget=5, trials=[trial]))
    mapped = eq.problem_from_mapping(BASE | {
        "feed": {"basis": "mass_fractions", "values": X}, "standard_gibbs_j_per_mol": qty([0., 1.], "kJ/mol"),
        "phases": {"mode": "fast-tested", "declaration_budget": 3, "trial_budget": 5,
                   "trials": [L | {"support": ["ethane", "methane"], "packing_guess": qty(20, "%"),
                                   "composition_guess": X, "amount": {"status": "free"}}]},
    })
    for problem in (typed, mapped):
        native = problem._native(model)
        assert not native.topology_declared and native.standard_gibbs_j_per_mol == [0., 1000.]
        discovery = native.discovery
        assert native.feed.kind == _core.FeedKind.MassFractions
        assert discovery is not None and discovery.trials is not None and discovery.mode == _core.DiscoveryMode.FastTested
        assert (discovery.declaration_budget, discovery.trial_budget) == (3, 5)
        phase, = discovery.trials
        assert (phase.support, phase.composition_guess, phase.packing_guess) == ([0, 1], [.5, .5], .2)
        with pytest.raises(ParameterError, match="phase count unknown"):
            eq.compile_problem(model, problem)
    assert isinstance(eq.problem_from_mapping(BASE | {"phases": "discover"}).phases, eq.Discover)


def test_prescribed_composition() -> None:
    model = held()
    x = {"water": .98, "sodium-cation": .01, "chloride-anion": .01}
    guess = [.96, .02, .02]
    typed = eq.Problem(T=298.15, P=eq.Free(1e5), prescribed_liquid_composition=x,
                       phases=[eq.Phase("L", kind="liquid"), eq.Phase("L2", kind="liquid", composition_guess=guess)])
    mapped = eq.problem_from_mapping({"T": 298.15, "P": {"free": True, "guess": 1e5},
        "prescribed_liquid_composition": x, "phases": [L, L | {"name": "L2", "composition_guess": guess}]})
    _same_rows(model, typed, mapped)


def test_reaction_source_standard(qty: Any) -> None:
    model = Mixture(parameters((ETHANE, ETHANE), [("k_ij", (0, 1), 0.)]))
    nu, inventory = {"s0": -2., "s1": 1.}, {"s0": 2., "s1": .2}
    law = eq.ReactionLogPolynomial(log(.3), 10., 0., 0., 300., 250., 350., "source", 1., 1e-7)
    typed = eq.Problem(T=260., P=1e5, feed=eq.Amounts(inventory), phases=[eq.Phase("L", kind="liquid")],
        neutral_reference=eq.NeutralReference(solvent="s0", solute_molality_ratios={"s1": 1.},
            standard_molality_mol_per_kg=1., species_reference={"s1": eq.SpeciesReference.PureGas}),
        reactions=[eq.Reaction(nu, name="R", correlation=law,
            reference=eq.ReactionReference(eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution, 1e5))])
    mapped = eq.problem_from_mapping(BASE | {"T": 260., "feed": {"basis": "amounts", "values": inventory},
        "neutral_reference": {"solvent": "s0", "solute_molality_ratios": {"s1": 1.},
            "standard_molality_mol_per_kg": qty(1000, "mmol/kg"), "species_reference": {"s1": "PureGas"}},
        "reactions": [{"name": "R", "stoichiometry": nu,
            "reference": {"source_basis": "RawMoleFractionInfiniteDilution", "reference_pressure_pa": qty(1., "bar")},
            "correlation": {"a": log(.3), "b": qty(18, "delta_degF"), "c": 0., "d": 0., "e": 1., "f": 1e-7,
                            "reference_temperature": qty(26.85, "degC"), "temperature_min": 250.,
                            "temperature_max": 350., "standard_state_id": "source"}}]})
    a, b = (eq.solve_equilibrium(model, p) for p in (typed, mapped))
    assert a.success and b.success and a.mole_fractions == b.mole_fractions


def test_solid_calorics_and_bounds(qty: Any) -> None:
    model = held(thermochemistry=halite_water_record())
    typed = halite_in_water(1., calorics=halite_calorics())
    solid = replace(typed.solids[0], pressure_min_pa=5e4, pressure_max_pa=2e5)
    typed.solids = [solid]
    interval, = solid.calorics
    form = interval.correlation.form
    assert isinstance(form, IdealShomate)
    ions = {"sodium-cation": 1., "chloride-anion": 1.}
    mapped = eq.problem_from_mapping(BASE | {"T": 298.15, "P": HALITE_P,
        "feed": {"basis": "molalities", "values": ions, "solvent": ["water"], "solvent_mass_kg": qty(1000, "g")},
        "neutral_reference": {"solvent": "water", "solute_molality_ratios": ions, "standard_molality_mol_per_kg": 1.},
        "solids": [{"name": "halite", "formula": ions, "amount": {"status": "free"},
            "reference": {"source_basis": "CommonMolalityInfiniteDilution", "reference_pressure_pa": HALITE_P},
            "molar_volume_m3_per_mol": qty(27.1, "cm**3/mol"), "correlation": HALITE_LAW,
            "pressure_min_pa": qty(.5, "bar"), "pressure_max_pa": qty(2, "bar"),
            "calorics": [{"lower": qty(interval.lower, "K"), "upper": interval.upper, "lower_inclusive": True,
                "upper_inclusive": True, "correlation": {"source_pressure": qty(1., "bar"),
                "form": {"kind": "shomate", "coefficients": form.coefficients,
                         "formation_enthalpy": qty(-411.1203, "kJ/mol")}}}]}]})
    _same_rows(model, typed, mapped)
    actual, = mapped._native(model).solids
    assert (actual.pressure_min_pa, actual.pressure_max_pa) == (5e4, 2e5)
    assert actual.molar_volume_m3_per_mol == pytest.approx(solid.molar_volume_m3_per_mol, rel=1e-10, abs=0)
    caloric, = actual.calorics
    assert caloric.correlation.source_pressure == interval.correlation.source_pressure
    actual_form = caloric.correlation.form
    assert isinstance(actual_form, IdealShomate) and actual_form.formation_enthalpy == form.formation_enthalpy


@pytest.mark.parametrize("kind, form_type, size", [
    ("polynomial", _core.IdealPolynomial, 2), ("dippr107", _core.IdealDIPPR107, 5),
    ("nasa7", _core.IdealNASA7, 7), ("nasa9", _core.IdealNASA9, 9),
])
def test_pinned_solid_interval(kind: str, form_type: type[Any], size: int, qty: Any) -> None:
    coefficients = [0.] * size
    anchors = {}
    if kind in ("polynomial", "dippr107"):
        coefficients[0] = qty(.025, "kJ/(mol*K)")
        anchors = {"reference_temperature": qty(25, "degC"), "reference_enthalpy": qty(-1., "kJ/mol"),
                   "reference_entropy": qty(.04, "kJ/(mol*K)")}
    else:
        coefficients[-2] = qty(45., "delta_degF")
    interval = {"lower": 250., "upper": 400., "lower_inclusive": True, "upper_inclusive": False,
                "correlation": {"source_pressure": 1e5, "form": {"kind": kind, "coefficients": coefficients, **anchors}}}
    solid = {"name": "A", "formula": X, "molar_volume_m3_per_mol": 1e-5, "equilibrium_constant": 1.,
             "reference": {"source_basis": "RawMoleFractionInfiniteDilution"}, "calorics": [interval],
             "amount": {"status": "pinned", "value": qty(0, "%")}}
    mapped, = eq.problem_from_mapping(BASE | {"solids": [solid]}).solids
    assert isinstance(mapped.amount, eq.Pinned) and not mapped.calorics[0].upper_inclusive
    form = mapped.calorics[0].correlation.form
    assert isinstance(form, form_type) and form.coefficients[0 if anchors else -2] == 25.
    if isinstance(form, _core.IdealPolynomial | _core.IdealDIPPR107):
        assert (form.reference_temperature, form.reference_enthalpy, form.reference_entropy) == (298.15, -1000., 40.)


@pytest.mark.parametrize("field, value", [
    ("lower", True), ("upper", False), ("source_pressure", True), ("reference_temperature", True),
    ("reference_enthalpy", False), ("reference_entropy", True), ("coefficients", [1., False]),
    ("coefficients", {1., 2.}), ("formation_enthalpy", False),
])
def test_invalid_caloric_number(field: str, value: object) -> None:
    form: dict[str, Any] = {"kind": "polynomial", "coefficients": [1., 2.], "reference_temperature": 298.,
                            "reference_enthalpy": 0., "reference_entropy": 0.}
    if field == "formation_enthalpy":
        form = {"kind": "shomate", "coefficients": [0.] * 8, "formation_enthalpy": 0.}
    correlation: dict[str, Any] = {"source_pressure": 1e5, "form": form}
    interval: dict[str, Any] = {"lower": 250., "upper": 400., "lower_inclusive": True, "upper_inclusive": False,
                                "correlation": correlation}
    next(record for record in (interval, correlation, form) if field in record)[field] = value
    solid = {"name": "A", "formula": X, "molar_volume_m3_per_mol": 1e-5, "equilibrium_constant": 1.,
             "reference": {"source_basis": "RawMoleFractionInfiniteDilution"}, "calorics": [interval]}
    with pytest.raises(ParameterError, match=field.removesuffix("s")):
        eq.problem_from_mapping(BASE | {"solids": [solid]})


@pytest.mark.parametrize("extra, reason", [
    ({"enthalpy_j": 1., "enthalpy_j_per_mol": 2.}, "both extensive and molar"),
    ({"topology_declared": False}, "phase count unknown"),
    ({"reactions": [{"stoichiometry": {"methane": -1., "ethane": 1.}, "equilibrium_constant": 1.,
                     "affinity_j_per_mol": 1.}]}, "at most one target"),
])
def test_native_conflicts(extra: dict[str, Any], reason: str) -> None:
    model = mixture()
    mapped = eq.problem_from_mapping(BASE | extra)
    if "reactions" in extra:
        extra = {"reactions": [eq.Reaction(**extra["reactions"][0])]}
    typed = eq.Problem(T=250., P=1e5, feed=eq.Amounts(X), phases=[eq.Phase("L", kind="liquid")], **extra)
    for problem in (typed, mapped):
        with pytest.raises(ParameterError, match=reason):
            eq.compile_problem(model, problem)


@pytest.mark.parametrize("extra", [
    {"typo": 1}, {"T": {"value": 300., "unit": "K"}}, {"P": {"free": True, "value": 1e5}},
    {"phases": [L | {"typo": 1}]}, {"phases": {"trials": [L | {"amount": {"status": "free", "value": 0.}}]}},
    {"phases": {"trial_buget": 1}}, {"feed": {"basis": "amounts", "values": X, "solvent": ["water"]}},
    {"critical": {"density_nodes": [1.]}}, {"spinodal": {"typo": 0}}, {"azeotrope": "false"},
    {"critical": {"density_guess_mol_per_m3": True}}, {"critical": {"mode_guess": [1., False]}},
    {"spinodal": {"density_nodes": [True, 2.]}},
    {"critical": {"mode_guess": {1., -1.}}}, {"critical": {"mode_guess": {0: 1., 1: -1.}}},
    {"spinodal": {"density_nodes": b"\x01\x02"}},
    {"envelope": {}}, {"envelope": {"target": 0}}, {"envelope": {"kind": "LogPressure"}},
    {"envelope": {"kind": "LogTemperature"}}, {"envelope": {"kind": "LogK", "target": 0}},
    {"envelope": {"kind": "LogK", "target": 0, "component": False}},
    {"envelope": {"kind": "LogPressure", "target": True}},
    {"envelope": {"kind": "logK", "target": 0, "component": 0}}, {"envelope": {"units": "Pa"}},
    {"reactions": [{"stoichiometry": X, "reference": {"source_basis": "RawMoleFractionInfiniteDilution", "typo": 1}}]},
    {"reactions": [{"stoichiometry": X, "correlation": {"typo": 1}}]},
    {"solids": [{"name": "A", "formula": X, "molar_volume_m3_per_mol": .001, "calorics": [{"typo": 1}],
                 "reference": {"source_basis": "RawMoleFractionInfiniteDilution"}}]},
])
def test_malformed_record(extra: dict[str, Any]) -> None:
    with pytest.raises(ParameterError):
        eq.problem_from_mapping(BASE | extra)


def test_conflicting_dimensions(qty: Any) -> None:
    model = mixture()
    for extra in ({"T": qty(250., "delta_degC")}, {"P": {"free": True, "guess": qty(1, "K")}},
                  {"volume_m3": qty(1., "L/mol")}, {"spinodal": {"density_nodes": qty([1, 2], "kg/m**3")}},
                  {"phases": [L | {"amount": {"status": "pinned", "value": qty(1, "mol")}}]}):
        with pytest.raises(ParameterError):
            eq.problem_from_mapping(BASE | extra)._native(model)
