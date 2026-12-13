"""Issue 320 numerical verification of named first derivatives on a solved equilibrium."""

from enum import Enum
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, Pure, ThermochemistryPacket, _core, equilibrium as eq, regression
from tests.native_inputs import decode, mea_cp
from tests.packets import PACKETS

Kind = eq.SolvedStateObservableKind
Status = eq.SolvedStateActionStatus
Observable = eq.SolvedStateObservable
Direction = eq.SolvedStateActionDirection


def propane() -> Pure:
    return Pure(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", ["propane"])]))


def methane_ethane(*components: str) -> Mixture:
    return Mixture(Parameters.from_packets(PACKETS, [("gross-2001-methane-ethane/3", list(components))]))


def flash_problem(P: float = 3.75e6) -> eq.Problem:
    return eq.Problem(T=250.0, P=P, feed=eq.Amounts({"methane": 0.3, "ethane": 0.7}),
                      phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")])


def verify(
    case: int, model: Mixture | Pure, state: eq.EquilibriumResult, compiled: _core.CompiledSystem,
    of: str | tuple[str, str] | tuple[str, str, str], wrt: str | tuple[str, str],
    observable: eq.SolvedStateObservable, direction: eq.SolvedStateActionDirection, reference: float,
) -> None:
    native = eq.solved_state_first_actions(compiled, state, [observable], [direction])[0].results[0]
    supplied = eq.derivative(model, state, of, wrt, compiled=compiled)
    default = eq.derivative(model, state, of, wrt)
    assert state.success, state.message
    assert default.action is not None, default.diagnostic_message
    print(f"#{case} action={default.action!r} reference={reference!r} relative_error={abs(default.action/reference - 1)!r} "
          f"compiled_action={supplied.action!r} native_action={native.action!r} unit={native.unit!r} "
          f"value={default.value!r} status={default.status}")
    assert default.status == supplied.status == native.status == Status.Available
    assert default.action == pytest.approx(reference, rel=1e-6, abs=0.0)
    if case != 7:
        assert (supplied.action, supplied.value, supplied.unit, supplied.order, supplied.diagnostic_message) == (
            native.action, native.value, native.unit, native.order, native.diagnostic_message)
        assert default.action == pytest.approx(native.action, rel=1e-9, abs=0.0)


def difference(compiled: _core.CompiledSystem, state: eq.EquilibriumResult, observable: eq.SolvedStateObservable,
               direction: eq.SolvedStateActionDirection, step: float) -> float:
    [check] = eq.solved_state_difference(compiled, state, [observable], direction, step, 1e-6, 10.0)
    print(f"difference {check.label} step={step!r} exact={check.exact!r} finite_difference={check.difference!r} "
          f"roundoff={check.roundoff!r} status={check.status}")
    assert check.status == "passed", check.cause
    return check.difference


def test_propane_saturation_pressure_temperature_derivative() -> None:
    model = propane()
    problem = model.saturation(300.0)
    state, compiled = eq.solve_equilibrium(model, problem), eq.compile_problem(model, problem)
    assert state.pressure == pytest.approx(998660.90, abs=0.01)
    observable, direction = Observable(Kind.Pressure), Direction(1.0, 0.0, [0.0], [])
    verify(1, model, state, compiled, "Pressure", "temperature_k", observable, direction,
           difference(compiled, state, observable, direction, 1e-3))


def test_propane_saturation_boundary_refusal_with_heat_capacity() -> None:
    model = propane()
    state = eq.solve_equilibrium(model, model.saturation(300.0))
    assert state.success and state.amounts == [1., 0.]
    event = eq.BoundaryEvent(eq.BoundaryKind.PhaseAppears, "V", state, eq.BoundaryPath(Direction(1, 0, [0], [])))
    fraction = ("PhaseFraction", "V")
    failed = eq.boundary_actions(model, event, [fraction]).event
    expected = (eq.BoundaryStatus.SingularJacobian, "singular_jacobian")
    assert (failed.status, failed.cause) == expected
    for source in (failed, event):
        refused = eq.boundary_actions(model, source, [fraction, "EquilibriumIsobaricHeatCapacity"]).event
        assert (refused.status, refused.cause) == expected
        assert refused.before.actions is refused.after.actions is None


def test_methane_ethane_flash_and_discovery_derivatives() -> None:
    model = methane_ethane("methane", "ethane")
    problem = flash_problem()
    assert problem.feed is not None
    state = eq.tp_flash(model, T=250.0, P=3.75e6, feed=problem.feed)
    compiled = eq.compile_problem(model, problem)
    x, y = (state.phase_mole_fractions(i)[0] for i in (0, 1))
    lever = (1 - x) / (y - x)
    print(f"lever-rule methane mole fractions x_L={x!r} y_V={y!r}")
    feed = Direction(0.0, 0.0, [1.0, 0.0], [])
    verify(2, model, state, compiled, ("PhaseAmount", "V"), ("feed_amounts_mol", "methane"),
           Observable(Kind.PhaseAmount, 1), feed, lever)
    observable, warm = Observable(Kind.PhaseMoleFraction, 1, 0), Direction(1.0, 0.0, [0.0, 0.0], [])
    verify(3, model, state, compiled, ("PhaseMoleFraction", "V", "methane"), "temperature_k", observable, warm,
           difference(compiled, state, observable, warm, 1e-3))
    discovered = eq.solve_equilibrium(model, eq.Problem(T=250.0, P=3.75e6, feed=problem.feed, phases=eq.Discover()))
    assert discovered.declaration is not None
    assert [phase.name for phase in discovered.declaration.phases] == ["L1", "L2"]
    verify(7, model, discovered, eq.compile_problem(model, discovered.declaration), ("PhaseAmount", "L2"),
           ("feed_amounts_mol", "methane"), Observable(Kind.PhaseAmount, 1), feed, lever)


@pytest.mark.parametrize(("kind", "stored_value"), [
    (Kind.EquilibriumIsobaricHeatCapacity, 15),
    (Kind.SolidAmount, 16),
    (Kind.SolidSaturationIndex, 17),
])
def test_legacy_solved_state_observable_values(kind: eq.SolvedStateObservableKind, stored_value: int) -> None:
    kind_enum: Any = Kind
    assert isinstance(kind, Enum) and kind.value == stored_value
    assert Observable(kind_enum(stored_value)).kind == kind


def test_phase_identification_and_system_properties() -> None:
    species = ["benzene", "toluene"]
    records = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    model = Mixture(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", species)],
                    k_ij={("benzene", "toluene"): 0.0}), thermochemistry=records.select(species))
    # The Check 11 source probe records 692155.2824229583 Pa before rounding the table heading.
    problem = eq.Problem(T=450.0, P=692155.2824229583, feed=eq.Amounts(dict.fromkeys(species, 1.0)), phases=eq.Discover())
    state = eq.solve_equilibrium(model, problem)
    assert state.success and state.declaration is not None, state.message
    compiled = eq.compile_problem(model, state.declaration)
    branch = _core.DensityBranch
    assert state.identified_phase_states(compiled) == [branch.Liquid, branch.Vapor]
    assert state.fluid_amount_mol == pytest.approx(2.0, rel=1e-10, abs=0.0)
    phases = [model.state(450.0, rho=rho, x=state.phase_mole_fractions(i)) for i, rho in enumerate(state.molar_densities)]
    prop = _core.PropertyObservable
    default = Observable(Kind.PhaseProperty)
    assert default.property == prop.IdealEnthalpy
    implicit = eq.derivative(model, state, default, "temperature_k", compiled=compiled)
    for selector, reference, unit in ((prop.IdealEnthalpy, phases[0].ideal_enthalpy, "J/mol"),
                                      (prop.TotalEntropy, phases[0].total_entropy, "J/(mol K)")):
        of = Observable(Kind.PhaseProperty, property=selector)
        row = eq.derivative(model, state, of, "temperature_k", compiled=compiled)
        assert row.observable.property == selector and row.unit == unit
        assert reference is not None and row.value == pytest.approx(reference, rel=1e-10, abs=0.0)
        assert row.action is not None
        if selector == prop.IdealEnthalpy:
            assert (implicit.value, implicit.action, implicit.unit) == (row.value, row.action, row.unit)
    properties = [Kind.SystemEnthalpy, Kind.SystemEntropy, Kind.SystemInternalEnergy, Kind.SystemVolume]
    phase_values: list[list[float | None]] = [
        [p.total_enthalpy for p in phases], [p.total_entropy for p in phases],
        [p.total_internal_energy for p in phases], [1.0 / p.molar_density for p in phases]]
    for kind, values, expected, rounding in zip(properties, phase_values,
        (133229.806, 587.37520, 130491.651, 3.9559838e-3), (0.0005, 0.000005, 0.0005, 0.5e-10), strict=True):
        reference = 0.0
        for n, v in zip(state.amounts, values, strict=True):
            assert v is not None
            reference += n * v
        total = state.system_property(compiled, kind)
        molar = state.system_property(compiled, kind, molar=True)
        print(f"{kind} extensive={total.value!r} {total.unit}, per mole={molar.value!r} {molar.unit}")
        assert total.status == molar.status == Status.Available
        assert total.value == pytest.approx(reference, rel=1e-10, abs=0.0)
        assert total.value == pytest.approx(expected, rel=0.0, abs=rounding)
        assert molar.value == pytest.approx(reference / 2.0, rel=1e-10, abs=0.0)
    direction = Direction(1.0, 0.0, [0.0, 0.0], [])
    for check in eq.solved_state_difference(compiled, state, [Observable(k) for k in properties[1:]], direction, 1e-4, 1e-6, 10.0):
        print(f"{check.label} d/dT={check.exact!r} difference={check.difference!r}")
        assert check.status == "passed", check.cause

    gas = methane_ethane("methane", "ethane")
    flash = flash_problem()
    flash.feed = eq.Amounts({"methane": 0.5, "ethane": 0.5})
    state = eq.solve_equilibrium(gas, flash)
    assert state.success, state.message
    compiled = eq.compile_problem(gas, flash)
    assert state.identified_phase_states(compiled) == [branch.Liquid, branch.Unspecified]
    assert state.system_property(compiled, Kind.SystemEntropy).status == Status.MissingThermochemistry
    assert state.system_property(compiled, Kind.SystemVolume).value == pytest.approx(
        sum(n / rho for n, rho in zip(state.amounts, state.molar_densities, strict=True)), rel=1e-10, abs=0.0)


def test_reacting_mea_carbamate_and_enthalpy_derivatives() -> None:
    data = mea_cp()
    model = Mixture(Parameters.from_mapping(data["parameters"]), thermochemistry=decode(data["thermochemistry"]))
    problem = decode(data["observations"][0]["fields"]["problem"])
    problem.temperature, problem.pressure = _core.FreeValue.fixed(298.15), _core.FreeValue.fixed(1e5)
    state, compiled = eq.solve_equilibrium(model, problem), eq.compile_problem(model, problem)
    n = len(model.component_ids)
    observable = Observable(Kind.PhaseMoleFraction, 0, model.component_ids.index("carbamate-anion"))
    of = ("PhaseMoleFraction", "L", "carbamate-anion")
    co2 = [float(i == "carbon-dioxide") for i in model.component_ids]
    warm, feed = Direction(1.0, 0.0, [0.0] * n, []), Direction(0.0, 0.0, co2, [])
    verify(4, model, state, compiled, of, ("feed_amounts_mol", "carbon-dioxide"), observable, feed,
           difference(compiled, state, observable, feed, 1e-4))
    verify(5, model, state, compiled, of, "temperature_k", observable, warm,
           difference(compiled, state, observable, warm, 1e-3))
    observable = Observable(Kind.SystemEnthalpy)
    total = state.system_property(compiled, Kind.SystemEnthalpy).value
    molar = state.system_property(compiled, Kind.SystemEnthalpy, molar=True).value
    assert total is not None and state.fluid_amount_mol is not None
    print(f"MEA H={total!r}, N_eq={state.fluid_amount_mol!r}, N_feed={compiled.feed_total!r}, "
          f"H/N_eq={molar!r}, H/N_feed={total / compiled.feed_total!r}")
    assert molar == pytest.approx(total / state.fluid_amount_mol, rel=1e-10, abs=0.0)
    assert molar == pytest.approx(-279296.09, abs=0.005, rel=0.0)
    enthalpies = []
    for temperature in (298.149, 298.151):
        neighbor = decode(data["observations"][0]["fields"]["problem"])
        neighbor.temperature, neighbor.pressure = _core.FreeValue.fixed(temperature), _core.FreeValue.fixed(1e5)
        solved, system = eq.solve_equilibrium(model, neighbor), eq.compile_problem(model, neighbor)
        read = eq.solved_state_first_actions(system, solved, [observable], [Direction(0.0, 0.0, [0.0] * n, [])])[0].results[0]
        print(f"enthalpy neighbor T={temperature!r} H={read.value!r} status={read.status}")
        assert solved.success and read.status == Status.Available and read.value is not None
        enthalpies.append(read.value)
    verify(6, model, state, compiled, "SystemEnthalpy", "temperature_k", observable, warm,
           (enthalpies[1] - enthalpies[0]) / (298.151 - 298.149))


def test_native_observable_and_active_parameter_index() -> None:
    base = propane()
    active = regression.active_parameter(base.parameters, "dispersion_energy_over_k", "propane")
    model = Pure(base.parameters, active_parameters=[active])
    state = eq.solve_equilibrium(model, model.saturation(300.0))
    observable = Observable(Kind.Pressure)
    direction = Direction(0.0, 0.0, [0.0], [1.0])
    named = eq.derivative(model, state, observable, ("active_parameters", 0))
    native = eq.derivative(model, state, observable, direction)
    print(f"active dispersion_energy_over_k action={named.action!r} native_direction={native.action!r}")
    assert named.action == native.action and named.action is not None and named.action < 0.0


def test_boundary_locator_dimensions() -> None:
    quantity = pytest.importorskip("pint").get_application_registry().Quantity
    radii = eq.BoundaryControls(quantity(2., "delta_degC"), quantity(.5, "bar"), [quantity(50., "mmol")])
    assert (radii.temperature_k, radii.pressure_pa, radii.feed_amounts_mol) == (2., 50000., [.05])
    with pytest.raises(ValueError, match="temperature increment"):
        eq.BoundaryControls(quantity(2., "degC"), 0., [])


def test_result_model_ownership(monkeypatch: pytest.MonkeyPatch) -> None:
    model, reversed_model = methane_ethane("methane", "ethane"), methane_ethane("ethane", "methane")
    problem = flash_problem()
    state, compiled = eq.solve_equilibrium(model, problem), eq.compile_problem(model, problem)

    def native_action(*args: object) -> None:
        pytest.fail("native action called with the wrong model")

    monkeypatch.setattr(eq, "solved_state_first_actions", native_action)
    with pytest.raises(ValueError, match="different model") as refusal:
        eq.derivative(reversed_model, state, ("PhaseAmount", "V"), ("feed_amounts_mol", "methane"), compiled=compiled)
    print(refusal.value)
    event = eq.BoundaryEvent(eq.BoundaryKind.PhaseAppears, "V", state, eq.BoundaryPath(Direction(1, 0, [0, 0], [])))
    with pytest.raises(ValueError, match="different model"):
        eq.boundary_actions(reversed_model, event, [("PhaseFraction", "V")], compiled=compiled)
    with pytest.raises(ValueError, match="different model"):
        eq.derivative(reversed_model, state, "unknown_kind", "unknown_direction")


def test_central_refusal_precedes_compiled_origin() -> None:
    model, wrong_model = methane_ethane("methane", "ethane"), propane()
    refused = eq.solve_equilibrium(model, flash_problem(1e5))
    assert refused.convergence.cause == "phases_coalesced" and refused.declaration is not None
    event = eq.BoundaryEvent(eq.BoundaryKind.PhaseAppears, "V", refused, eq.BoundaryPath(Direction(1, 0, [0, 0], [])))
    for reads in ([], [("PhaseFraction", "V")]):
        failed = eq.boundary_actions(model, event, reads).event
        assert failed.status == eq.BoundaryStatus.CoalescedPhases and failed.cause == "phases_coalesced"
        assert failed.before.actions is failed.after.actions is None
    for valid in (("PhaseFraction", 0), ("PhaseLogFugacityCoefficient", 0, 0)):
        row = eq.derivative(model, refused, valid, "temperature_k")
        assert row.status == Status.CentralSolveUnavailable and row.observable.property is None
    foreign = eq.compile_problem(wrong_model, wrong_model.saturation(300.0))
    for system in (None, foreign):
        result = eq.derivative(model, refused, ("PhaseAmount", "V"), "temperature_k", compiled=system)
        print(f"coalescence foreign={system is not None} status={result.status} value={result.value} action={result.action}")
        assert (result.status, result.value, result.action) == (Status.CentralSolveUnavailable, None, None)
    with pytest.raises(ValueError, match="different model"):
        eq.derivative(wrong_model, refused, ("PhaseAmount", "V"), "temperature_k", compiled=foreign)
    solved = eq.solve_equilibrium(model, flash_problem())
    with pytest.raises(ValueError, match="central result does not match the compiled system") as refusal:
        eq.derivative(model, solved, ("PhaseAmount", "V"), "temperature_k", compiled=foreign)
    print(refusal.value)
    for invalid in ("PhaseFraction", ("PhaseLogFugacityCoefficient", 0), ("PhaseFraction", 0, 0)):
        with pytest.raises(ValueError, match="observable"):
            eq.derivative(model, refused, invalid, "temperature_k")
        for source in (event, failed):
            with pytest.raises(ValueError, match="observable"):
                eq.boundary_actions(model, source, [invalid])


@pytest.mark.parametrize("of", ["Pressure", ("PhaseAmount", "V"), ("PhaseFraction", "V"),
                                ("PhaseLogFugacityCoefficient", "V", "ethane")])
def test_missing_discovery_declaration(of: str | tuple[str, str] | tuple[str, str, str]) -> None:
    model = methane_ethane("methane", "ethane")
    discovered = eq.solve_equilibrium(model, eq.Problem(T=190.0, P=1e6, feed=eq.Amounts({"methane": 0.5, "ethane": 0.5}),
        phases=eq.Discover(mode="fast", declaration_budget=0)))
    assert discovered.declaration is None and "declaration budget exhausted" in discovered.message
    with pytest.raises(ValueError, match="no recorded declaration.*declaration budget exhausted") as refusal:
        eq.derivative(model, discovered, of, "temperature_k")
    compiled = eq.compile_problem(model, flash_problem())
    supplied = eq.derivative(model, discovered, of, "temperature_k", compiled=compiled)
    if isinstance(of, tuple):
        assert supplied.observable.phase == 1
        if len(of) == 3:
            assert supplied.observable.component == 1
    else:
        with pytest.raises(ValueError, match="unknown phase"):
            eq.derivative(model, discovered, ("PhaseFraction", "unknown"), "temperature_k", compiled=compiled)
    print(f"{refusal.value}; supplied={supplied.status} value={supplied.value} action={supplied.action}")
    assert (supplied.status, supplied.value, supplied.action) == (Status.CentralSolveUnavailable, None, None)


def test_detached_declaration_and_propane_refusals() -> None:
    model = propane()
    state = eq.solve_equilibrium(model, model.saturation(300.0))
    declaration = state.declaration
    assert declaration is not None
    declaration.temperature = _core.FreeValue.fixed(310.0)
    assert state.declaration is not None and state.declaration.temperature.value == 300.0
    missing = eq.derivative(model, state, "SystemEnthalpy", "temperature_k")
    print(f"missing thermochemistry status={missing.status} value={missing.value} action={missing.action}")
    assert missing.status == Status.MissingThermochemistry and missing.action is None
    with pytest.raises(ValueError, match="free pressure is a solved output") as refusal:
        eq.derivative(model, state, "Pressure", "pressure_pa")
    print(refusal.value)
    for of, wrt in (("bad_kind", "temperature_k"), (("PhaseAmount", "bad_phase"), "temperature_k"),
                    (("PhaseMoleFraction", 0, "bad_component"), "temperature_k"), ("Pressure", "bad_direction")):
        with pytest.raises((AttributeError, KeyError, TypeError, ValueError), match="bad_") as unknown:
            eq.derivative(model, state, of, wrt)
        print(unknown.value)


def test_solved_phase_selectors_and_missing_calorics() -> None:
    model, problem = methane_ethane("methane", "ethane"), flash_problem()
    state, compiled = eq.solve_equilibrium(model, problem), eq.compile_problem(model, problem)
    assert state.success, state.message
    fields: list[eq.SolvedStateObservableKind] = [
        Kind.PhaseCompressibilityFactor, Kind.PhaseIsothermalCompressibility, Kind.PhaseIsobaricExpansivity,
        Kind.PhaseSpeedOfSound, Kind.PhaseJouleThomsonCoefficient, Kind.PhaseLogFugacityCoefficient, Kind.PhaseFraction,
    ]
    selected = [Observable(k, 0, 0) if k == Kind.PhaseLogFugacityCoefficient else Observable(k, 0) for k in fields]
    selected.append(Observable(Kind.PhaseLogFugacityCoefficient, 0, 1))
    assert Observable(Kind.PhaseMoleFraction).component == 0
    assert Observable(Kind.PhaseLogFugacityCoefficient, component=0).phase is None
    assert selected[0].phase == 0 and selected[0].component is None
    for observable in selected:
        assert observable.property is None
        with pytest.raises(ValueError, match="selector"):
            Observable(observable.kind, observable.phase, observable.component, property=_core.PropertyObservable.IdealEnthalpy)
    warm = Direction(1, 0, [0, 0], [])
    batch = eq.solved_state_first_actions(compiled, state, selected, [warm])[0]
    assert [r.unit for r in batch.results] == ["1", "1/Pa", "1/K", "m/s", "K/Pa", "1", "1", "1"]
    for r in batch.results:
        assert r.observable.property is None
        if r.observable.kind in (Kind.PhaseSpeedOfSound, Kind.PhaseJouleThomsonCoefficient):
            assert r.status == Status.MissingThermochemistry and r.value is None and r.action is None
        else:
            assert r.status == Status.Available and r.value is not None and r.action
    assert batch.results[5].value != batch.results[7].value
    for ordinal, kind in enumerate(fields, 24):
        assert isinstance(kind, Enum) and kind.value == ordinal
        with pytest.raises(ValueError):
            eq.derivative(model, state, kind.name, "temperature_k")
        with pytest.raises(ValueError):
            eq.derivative(model, state, (kind.name, 0) if kind == Kind.PhaseLogFugacityCoefficient else (kind.name, 0, 0),
                          "temperature_k")
        with pytest.raises(ValueError):
            eq.solved_state_first_actions(compiled, state, [Observable(kind)], [warm])
        with pytest.raises(ValueError):
            wrong = Observable(kind, 0) if kind == Kind.PhaseLogFugacityCoefficient else Observable(kind, 0, 0)
            eq.solved_state_first_actions(compiled, state, [wrong], [warm])
    for of in (("PhaseFraction", 2), ("PhaseLogFugacityCoefficient", "V", 2),
               ("PhaseLogFugacityCoefficient", "V", "unknown")):
        with pytest.raises(ValueError):
            eq.derivative(model, state, of, "temperature_k")


def test_solved_liquid_split_missing_ion_mass() -> None:
    import json

    from tests.native_inputs import A_RECORD, records
    from tests.packets import parameters_json

    names = ("water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion")
    mapping = json.loads(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7).read_text())
    for component in mapping["components"]:
        if component["component_id"] == "sodium-cation":
            del component["fixed"]["molar_mass"]
    model = Mixture(Parameters.from_mapping(mapping, components=names), thermochemistry=records(*(A_RECORD for _ in names)))
    feed = eq.Amounts(dict(zip(names, (0.646925133827633, 0.07045345803743744, 0.22564721508764596,
                                      0.028487096523641797, 0.028487096523641797), strict=True)))
    problem = eq.Problem(T=293.15, P=1e5, feed=feed, row_tolerance=1e-10, phases=[
        eq.Phase("Lw", kind="liquid", composition_guess=(0.80, 0.05, 0.05, 0.05, 0.05)),
        eq.Phase("Lo", kind="liquid", composition_guess=(0.20, 0.10, 0.6998, 0.0001, 0.0001))])
    state, compiled = eq.solve_equilibrium(model, problem), eq.compile_problem(model, problem)
    assert state.success, state.message
    fields = [Observable(k, 0) for k in (Kind.PhaseSpeedOfSound, Kind.PhaseJouleThomsonCoefficient,
              Kind.PhaseIsothermalCompressibility, Kind.PhaseIsobaricExpansivity, Kind.PhaseFraction)]
    sound, *others = eq.solved_state_first_actions(compiled, state, fields, [Direction(1, 0, [0] * len(names), [])])[0].results
    assert sound.status == Status.CentralPropertyUnavailable and "MissingMolarMass" in (sound.diagnostic_message or "")
    assert sound.action is None and sound.value is None
    assert all(r.status == Status.Available and r.value is not None and r.action is not None for r in others)


def test_solved_energy_order_is_local_to_the_requested_row() -> None:
    from tests.equilibrium.test_reference_calorics import CP, _action, _dimer, _EPS, _KIJ, _TEMP

    case = _dimer()
    fields = [Observable(Kind.PhaseIsothermalCompressibility, 0), Observable(Kind.PhaseLogFugacityCoefficient, 0, 1),
              Observable(Kind.PhaseFraction, 0)]
    lower = _action(case, [*fields, CP], _TEMP, _KIJ).results
    assert all(r.status == Status.Available and r.action is not None for r in lower)
    *others, refused = _action(case, [*fields, CP], _TEMP, _KIJ, _EPS).results
    assert refused.status == Status.EnergyOrderUnavailable and refused.action is None and refused.value == lower[-1].value
    assert [r.value for r in others] == [r.value for r in lower[:-1]]
    assert all(r.status == Status.Available and r.action is not None for r in others)
    assert others[-1].value == 1.0 and others[-1].action == pytest.approx(0.0, abs=1e-12)
