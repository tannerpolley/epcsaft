"""Check named SI quantities against their native route and retained independent values."""

from dataclasses import replace
import subprocess
import sys
from typing import Any

import numpy as np
import pytest

from epcsaft import (
    CaloricBasis,
    CaloricQuantity,
    FormationReference,
    GAS_CONSTANT_J_PER_MOL_K,
    DensityActionDirection,
    IdealCorrelation,
    IdealInterval,
    IdealPolynomial,
    Mixture,
    ParameterError,
    Parameters,
    ParameterActionDirection,
    PressureActionDirection,
    PropertyObservable,
    PropertyActionResult,
    PropertyActionStatus,
    Pure,
    StatePoint,
    StatePointError,
    ThermochemistryPacket,
    ThermochemistryRecord,
    _core,
    equilibrium as eq,
    regression,
)
from epcsaft.state_point import STATE_DERIVATIVE_PHASE_REFUSALS, STATE_INPUT_PAIRS, STATE_PROPERTY_DERIVATIVES, admit_state_input_pair
from tests.eos.test_neutral_properties import compare_fixed, neutral_model, new_rows
from tests.equilibrium.test_declared_starts import _mea_flash
from tests.equilibrium.test_molar_targets import benzene as benzene
from tests.equilibrium.test_neutral_coexistence import CASES, SOLVED, package_rows
from tests.equilibrium.test_solved_state_derivative import methane_ethane, propane
from tests.native_inputs import MEA, decode, halite_calorics, halite_in_water, halite_water_record, held, mea_cp, mea_mapping, parameters, same
from tests.packets import PACKETS, parameters_json


SYSTEM_READS = (
    ("SystemEnthalpy", "enthalpy"), ("SystemEntropy", "entropy"),
    ("SystemInternalEnergy", "internalEnergy"), ("SystemVolume", "volume"),
)


def check_system_read(evidence: Any, case: str, point: StatePoint, compiled: _core.CompiledSystem,
                      name: str, molar_name: str | None = None) -> float | None:
    assert point.result is not None
    native = point.result.system_property(compiled, getattr(eq.SolvedStateObservableKind, name), molar=molar_name is not None)
    key = molar_name or name
    value: float | None = point[key]
    evidence.compare(f"state-point/{case}/{key}", model=value, reference=native.value, unit=native.unit, status=str(native.status))
    assert getattr(point, key) == value
    assert point[key.lower()] == value
    recorded = point.property_results[key]
    assert recorded.status == native.status and recorded.unit == native.unit and recorded.value == native.value
    if native.status == eq.SolvedStateActionStatus.Available:
        assert native.value is not None and value is not None and value.hex() == native.value.hex()
    else:
        assert native.status == eq.SolvedStateActionStatus.MissingThermochemistry and value is None and native.value is None
    return value


@pytest.mark.parametrize(
    ("T", "P", "phase", "returned", "mismatch", "roots"),
    [
        (450.0, 3e6, "Liquid", "Liquid", False, 1),
        (450.0, 0.9e6, "Liquid", "Liquid", False, 2),
        (450.0, 3e6, "Vapor", "Liquid", True, 1),
        (600.0, 3e6, "Liquid", "Unknown", False, 1),
    ],
)
def test_native_branch_and_property_names(
    benzene: Pure, T: float, P: float, phase: str, returned: str, mismatch: bool, roots: int, evidence: Any
) -> None:
    model = benzene
    point = StatePoint(model, temperature=T, pressure=P, phase=phase)
    state = model.state(T, P=P, phase=phase.lower(), derived_properties=True)
    assert point.success and point.result is None
    assert (point.temperature, point.pressure, point.fraction, point.phaseFraction) == (T, P, (1.0,), (1.0,))
    assert point.phaseLabels == (phase[0],) and point.stateOfAggregation == (returned,)
    assert point.state.requested_density_branch == state.requested_density_branch
    assert point.state.returned_density_branch == state.returned_density_branch
    assert point.state.density_branch_mismatch is mismatch and point.state.stable_root_count == roots
    fields = {
        "density": state.molar_density,
        "compressibilityFactor": state.compressibility_factor,
        "compressibility": state.isothermal_compressibility,
        "enthalpy": state.total_enthalpy,
        "entropy": state.total_entropy,
        "internalEnergy": state.total_internal_energy,
        "heatCapacityCp": state.total_isobaric_heat_capacity,
        "heatCapacityCv": state.total_isochoric_heat_capacity,
        "logFugacityCoefficient": state.log_fugacity_coefficient,
        "speedOfSound": state.speed_of_sound,
        "jouleThomsonCoefficient": state.joule_thomson_coefficient,
    }
    for name, value in fields.items():
        assert getattr(point, name) == point[name.swapcase()] == value
    if (T, P, phase) == (450.0, 3e6, "Liquid"):
        assert point.compressibility == pytest.approx(4.410684e-9, rel=0.0, abs=0.5e-15)
        dv = (
            model.pressure_actions(
                T, P, phase="liquid", observables=[PropertyObservable.MolarVolumePressureDerivative], directions=[]
            )
            .results[0]
            .value
        )
        assert point["volume.Dpressure"] == dv and dv is not None
        same(evidence, "state-point/benzene/compressibility-from-volume", -dv, point.compressibility / point.density,
             atol=0.0, rtol=1e-10, temperature_K=T, pressure_Pa=P)


@pytest.fixture(scope="module")
def aromatics() -> Mixture:
    packet = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    return Mixture(
        Parameters.from_packets(
            PACKETS, [("feos-gross-sadowski-2001/1", ("benzene", "toluene"))], k_ij={("benzene", "toluene"): 0.0}
        ),
        thermochemistry=packet.select(["benzene", "toluene"]),
    )


@pytest.mark.parametrize("feed", (
    eq.Amounts({"benzene": 2.0, "toluene": 2.0}),
    eq.MoleFractions({"benzene": 0.5, "toluene": 0.5}),
    eq.MassFractions({"benzene": 0.47, "toluene": 0.53}),
    eq.Molalities({"toluene": 13.0}, solvent=("benzene",), solvent_mass_kg=1.0),
), ids=lambda feed: type(feed).__name__)
def test_feed_basis_matches_native_on_every_route(aromatics: Mixture, feed: eq.Feed, evidence: Any) -> None:
    model, T, P, Q = aromatics, 450.0, 3e6, 0.4
    x = eq.feed_composition(model, feed)
    liquid, vapor = eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")
    state = model.state(T, P=P, x=x, phase="liquid", derived_properties=True)
    point = StatePoint(model, feed=feed)
    for direct_pair, native_state in (
        (dict(temperature=T, pressure=P, phase="Liquid"), state),
        (dict(temperature=T, pressure=P, phase=liquid), state),
        (dict(temperature=T, density=state.molar_density), model.state(T, rho=state.molar_density, x=x, derived_properties=True)),
    ):
        point.update(**direct_pair)
        assert point.result is None and point.fraction == tuple(x)
        assert point.pressure == direct_pair.get("pressure", native_state.pressure)
        assert point.density == native_state.molar_density
        assert point.entropy == native_state.total_entropy

    pinned = (liquid, eq.Phase("V", kind="vapor", amount=eq.Pinned(Q)))
    sat = eq.solve_equilibrium(model, eq.Problem(T=T, P=eq.Free(), feed=feed, phases=pinned))
    assert sat.success and sat.pressure is not None, sat.message
    liquid_volume = 1.0 / state.molar_density
    split_volume = sum(share / rho for share, rho in zip(sat.phase_fractions, sat.molar_densities, strict=True))
    for name, pair, native_problem in (
        ("TP-declared", dict(temperature=T, pressure=sat.pressure, phase=(liquid, vapor)),
         eq.Problem(T=T, P=sat.pressure, feed=feed, phases=(liquid, vapor))),
        ("TP-discovery", dict(temperature=T, pressure=sat.pressure),
         eq.Problem(T=T, P=sat.pressure, feed=feed, phases=eq.Discover())),
        ("TQ", dict(temperature=T, phaseFraction=Q), None),
        ("PQ", dict(pressure=sat.pressure, phaseFraction=Q, temperature_guess=440.0),
         eq.Problem(T=eq.Free(440.0), P=sat.pressure, feed=feed, phases=pinned)),
        ("PH", dict(pressure=P, enthalpy=state.total_enthalpy, phase="Liquid", temperature_guess=440.0),
         eq.Problem(T=eq.Free(440.0), P=P, feed=feed, phases=(liquid,), enthalpy_j_per_mol=state.total_enthalpy)),
        ("PS", dict(pressure=P, entropy=state.total_entropy, phase="Liquid", temperature_guess=440.0),
         eq.Problem(T=eq.Free(440.0), P=P, feed=feed, phases=(liquid,), entropy_j_per_mol_k=state.total_entropy)),
        ("UV", dict(volume=liquid_volume, internalEnergy=state.total_internal_energy, phase="Liquid",
                    temperature_guess=440.0, pressure_guess=2e6),
         eq.Problem(T=eq.Free(440.0), P=eq.Free(2e6), feed=feed, phases=(liquid,),
                    volume_m3_per_mol=liquid_volume, internal_energy_j_per_mol=state.total_internal_energy)),
        ("TV", dict(temperature=T, volume=split_volume, phase=(liquid, vapor), pressure_guess=sat.pressure),
         eq.Problem(T=T, P=eq.Free(sat.pressure), feed=feed, phases=(liquid, vapor), volume_m3_per_mol=split_volume)),
    ):
        native = sat if native_problem is None else eq.solve_equilibrium(model, native_problem)
        point.update(**pair)
        assert point.result is not None
        assert native.success and point.success, (name, native.message, point.result.message)
        same(evidence, f"state-point/feed/{type(feed).__name__}/{name}/temperature", point.temperature, native.temperature,
             atol=0.0, rtol=0.0, pressure_pa=point.pressure, fluid_amount_mol=point.result.fluid_amount_mol)
        assert point.pressure == native.pressure
        assert point.result.feed_composition == native.feed_composition == x
        assert point.result.amounts == native.amounts
        assert point.phaseFraction == tuple(native.phase_fractions)
        for i, label in enumerate(point.phaseLabels):
            assert point.phase(label).density == native.molar_densities[i]
            assert point.phase(label).fraction == tuple(native.phase_mole_fractions(i))


def test_molality_feed_and_reference(evidence: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    model, molality, T, P = held(), 1.0, 298.15, 1e5
    ions = ("sodium-cation", "chloride-anion")
    feed = eq.Molalities.from_salts(model, {"NaCl": (dict.fromkeys(ions, 1), molality)}, solvent="water", solvent_mass_kg=1.0)
    options: dict[str, Any] = dict(solvent_fractions=(1.0, 0.0, 0.0), ions=ions, stoichiometry=(1, 1))
    point = StatePoint(model, feed=feed, temperature=T, pressure=P, phase="Liquid")
    x = eq.feed_composition(model, feed)
    state = model.state(T, P=P, x=x, phase="liquid", derived_properties=True)
    assert point.fraction == tuple(x)
    same(evidence, "state-point/NaCl/density", point.density, state.molar_density, atol=0.0, rtol=0.0)
    assert point.logFugacityCoefficient == state.log_fugacity_coefficient
    native = model.reference(T, P, **options).activity(molality)
    activity = point.reference(**options).activity(molality)
    for name in ("mean_ionic_molality_scale", "osmotic_coefficient"):
        same(evidence, f"state-point/NaCl/{name}", getattr(activity, name), getattr(native, name), atol=0.0, rtol=0.0)

    point.update(temperature=T, density=state.molar_density)
    resolved = model.reference(T, point.state.pressure, **options)

    def forward(self: Mixture, temperature: float, pressure: float, **kwargs: Any) -> Any:
        assert self is model and (temperature, pressure) == (resolved.T, resolved.P) and kwargs == options
        return resolved

    monkeypatch.setattr(Mixture, "reference", forward)
    assert point.reference(**options) is resolved


@pytest.mark.parametrize("option", ("neutral_reference", "row_tolerance"))
def test_one_phase_tp_forwards_individual_problem_options(option: str) -> None:
    model, p = held(), halite_in_water(1.0, pressure=1e5)
    settings: dict[str, Any] = {option: p.neutral_reference if option == "neutral_reference" else 2e-9}
    native = eq.solve_equilibrium(model, eq.Problem(T=p.T, P=p.P, feed=p.feed, phases=p.phases, **settings))
    point = StatePoint(model, temperature=p.T, pressure=p.P, feed=p.feed, phase="Liquid", **settings)
    assert native.success and point.success and point.result is not None
    assert point.density == native.molar_densities[0]
    declaration = point.result.declaration
    assert declaration is not None
    if option == "neutral_reference":
        assert declaration.neutral_reference is not None
        assert declaration.neutral_reference.solute_molality_ratios == [0.0, 1.0, 1.0]
    else:
        assert declaration.row_tolerance == settings[option]


@pytest.mark.parametrize(("coordinate", "unavailable"), (("temperature", float("nan")), ("pressure", float("inf")), ("pressure", None)))
def test_reference_rejects_unavailable_intensives(
    benzene: Pure, coordinate: str, unavailable: float | None, monkeypatch: pytest.MonkeyPatch
) -> None:
    point = StatePoint(benzene, temperature=450.0, density=8000.0)
    read = StatePoint.__getitem__
    monkeypatch.setattr(StatePoint, "__getitem__", lambda self, name: unavailable if name == coordinate else read(self, name))
    with pytest.raises(StatePointError, match="finite temperature and pressure"):
        point.reference(solvent_fractions=(1.0,))


@pytest.mark.parametrize(
    "phases",
    [
        ("Liquid", "Vapor"),
        None,
        eq.Discover(trials=(eq.Phase("trial liquid", kind="liquid"), eq.Phase("trial vapor", kind="vapor"))),
    ],
)
def test_equilibrium_mapping_and_updates(aromatics: Mixture, phases: Any) -> None:
    model, T, P = aromatics, 450.0, 692155.28
    x = {"toluene": 0.5, "benzene": 0.5}
    native_phases = (eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")) if phases else eq.Discover()
    if isinstance(phases, eq.Discover):
        native_phases = phases
    expected = eq.solve_equilibrium(model, eq.Problem(T=T, P=P, phases=native_phases, feed=eq.MoleFractions(x)))
    assert expected.success and expected.declaration is not None
    point = StatePoint(model, fraction={"benzene": 1.0})
    point.update(temperature=375.0, density=20.0)
    assert (
        StatePoint(model, fraction=(1.0, 0.0), temperature=375.0, density=20.0, reactions=(), solids=[]).pressure
        == point.pressure
    )
    point.update(temperature=T, pressure=P, fraction=x, phase=phases)
    fresh = StatePoint(model, fraction=x, temperature=T, pressure=P, phase=phases)
    assert point.phaseLabels == fresh.phaseLabels == tuple(p.name for p in expected.declaration.phases)
    assert point.stateOfAggregation == fresh.stateOfAggregation == ("Liquid", "Vapor")
    assert point.temperature == expected.temperature and point.pressure == expected.pressure
    assert point.phaseFraction == fresh.phaseFraction == tuple(expected.phase_fractions)
    assert point.fraction == tuple(expected.feed_composition)
    with pytest.raises(StatePointError, match=point.phaseLabels[1]):
        _ = point.density
    for k, label in enumerate(point.phaseLabels):
        view = point.phase(label)
        assert view.fraction == fresh.phase(label).fraction == tuple(expected.phase_mole_fractions(k))
        assert view.phaseFraction == expected.phase_fractions[k]
        assert view.density == fresh.phase(label).density == expected.molar_densities[k]
        native = model.state(T, rho=view.density, x=view.fraction, derived_properties=True)
        assert view["compressibilityFactor"] == native.compressibility_factor
        for name, prop in (
            ("enthalpy", "TotalEnthalpy"),
            ("entropy", "TotalEntropy"),
            ("internalEnergy", "TotalInternalEnergy"),
            ("heatCapacityCp", "TotalIsobaricHeatCapacity"),
            ("heatCapacityCv", "TotalIsochoricHeatCapacity"),
        ):
            observable = eq.SolvedStateObservable(
                eq.SolvedStateObservableKind.PhaseProperty, k, 0, getattr(PropertyObservable, prop)
            )
            native_value = eq.derivative(model, expected, observable, "temperature_k").value
            assert native_value is not None and view[name] == fresh.phase(label)[name] == native_value
    point.update(temperature=T, density=8000.0)
    fresh = StatePoint(model, fraction=x, temperature=T, density=8000.0)
    direct = model.state(T, rho=8000.0, x=(0.5, 0.5), derived_properties=True)
    assert point.pressure == fresh.pressure == direct.pressure
    assert list(point.stateOfAggregation) == ["Unknown"] and point.result is None
    point.update(temperature=T, pressure=3e6, phase=eq.Phase("sample", kind="liquid"))
    assert point.phase("sample").density == model.state(T, P=3e6, phase="liquid", x=x).molar_density


def test_discovered_aromatic_phase_identification_and_system_reads(
    aromatics: Mixture, evidence: Any, monkeypatch: pytest.MonkeyPatch,
) -> None:
    point = StatePoint(aromatics, feed=eq.Amounts({"benzene": 1.0, "toluene": 1.0}),
                       temperature=450.0, pressure=692155.2824229583)
    result = point.result
    assert result is not None and result.success and result.declaration is not None
    compiled = eq.compile_problem(aromatics, result.declaration)
    assert result.identified_phase_states(compiled) == [_core.DensityBranch.Liquid, _core.DensityBranch.Vapor]
    assert point.stateOfAggregation == ("Liquid", "Vapor")
    assert result.fluid_amount_mol == pytest.approx(2.0, rel=1e-10, abs=0.0)

    def unexpected_compile(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("a solved-state read recompiled the declaration")

    monkeypatch.setattr(eq, "compile_problem", unexpected_compile)
    for (name, molar_name), expected, expected_molar, rounding in zip(
        SYSTEM_READS,
        (133229.806, 587.37520, 130491.651, 3.9559838e-3),
        (66614.903, 293.68760, 65245.826, 1.9779919e-3),
        (0.0005, 0.000005, 0.0005, 0.5e-10),
        strict=True,
    ):
        total = check_system_read(evidence, "benzene-toluene", point, compiled, name)
        molar = check_system_read(evidence, "benzene-toluene", point, compiled, name, molar_name)
        assert total == pytest.approx(expected, rel=0.0, abs=rounding)
        assert molar == pytest.approx(expected_molar, rel=0.0, abs=rounding)
        if name != "SystemEnthalpy":
            direct = eq.derivative(aromatics, result, name, "temperature_k", compiled=compiled)
            assert direct.status == eq.SolvedStateActionStatus.Available and direct.action is not None
            check_action(evidence, f"benzene-toluene/{name}/temperature", point.derivative(name, "temperature"), direct)
    assert point.phase(point.phaseLabels[0]).enthalpy is not None
    for ph, label in enumerate(point.phaseLabels):
        for key, kind in (("compressibilityFactor", "PhaseCompressibilityFactor"),
                          ("compressibility", "PhaseIsothermalCompressibility"),
                          ("isobaricExpansivity", "PhaseIsobaricExpansivity"),
                          ("speedOfSound", "PhaseSpeedOfSound"),
                          ("jouleThomsonCoefficient", "PhaseJouleThomsonCoefficient"),
                          ("phaseFraction", "PhaseFraction")):
            direct = eq.derivative(aromatics, result, (kind, ph), "temperature_k", compiled=compiled)
            assert direct.status == eq.SolvedStateActionStatus.Available and direct.action
            check_action(evidence, f"{label}/{key}", point.derivative((key, label), "temperature"), direct)
        for i, component in enumerate(aromatics.component_ids):
            direct = eq.derivative(aromatics, result, ("PhaseLogFugacityCoefficient", ph, i), "pressure_pa", compiled=compiled)
            assert direct.status == eq.SolvedStateActionStatus.Available and direct.action
            check_action(evidence, f"{label}/phi/{component}",
                         point.derivative(("logFugacityCoefficient", label, component), "pressure"), direct)


def test_discovered_methane_ethane_without_thermochemistry(evidence: Any) -> None:
    model = methane_ethane("methane", "ethane")
    point = StatePoint(model, feed=eq.Amounts({"methane": 0.3, "ethane": 0.7}), temperature=250.0, pressure=3.75e6)
    result = point.result
    assert result is not None and result.success and result.declaration is not None
    compiled = eq.compile_problem(model, result.declaration)
    assert result.identified_phase_states(compiled) == [_core.DensityBranch.Liquid, _core.DensityBranch.Unspecified]
    assert point.stateOfAggregation == ("Liquid", "Unknown")
    for name, molar_name in SYSTEM_READS:
        total = check_system_read(evidence, "methane-ethane", point, compiled, name)
        molar = check_system_read(evidence, "methane-ethane", point, compiled, name, molar_name)
        assert (total is None) == (molar is None) == (name != "SystemVolume")


def test_supplied_discovery_support_restricts_the_search(aromatics: Mixture) -> None:
    restricted = eq.Discover(trials=[eq.Phase("toluene vapor", kind="vapor", support=["toluene"])])
    point = StatePoint(aromatics, temperature=450.0, pressure=692155.28, fraction=(0.5, 0.5), phase=restricted)
    expected = eq.solve_equilibrium(
        aromatics,
        eq.Problem(T=450.0, P=692155.28, phases=restricted, feed=eq.MoleFractions({"benzene": 0.5, "toluene": 0.5})),
    )
    assert expected.success and point.phaseFraction == tuple(expected.phase_fractions) == (1.0,)
    assert point.density == expected.molar_densities[0]
    point.update(temperature=450.0, pressure=692155.28)
    assert point.success and len(point.phaseFraction) == 2


def test_failed_result_and_declaration_refusal(aromatics: Mixture) -> None:
    point = StatePoint(
        aromatics, fraction=(0.5, 0.5), temperature=450.0, pressure=692155.28, phase=eq.Discover(trial_budget=1)
    )
    assert point.result is not None and not point.success and "budget" in point.result.message
    with pytest.raises(StatePointError) as failure:
        _ = point.fraction
    assert str(failure.value) == point.result.message
    with pytest.raises(StatePointError) as failure:
        point.reference(solvent_fractions=(0.5, 0.5))
    assert str(failure.value) == point.result.message
    with pytest.raises(ParameterError, match="infeasible_inventory"):
        point.update(temperature=450.0, pressure=3e6, phase=eq.Phase("sample", kind="liquid", support=["benzene"]))
    assert point.result is not None and not point.success
    point.update(temperature=450.0, pressure=3e6, phase="Liquid")
    assert point.success and point.result is None
    saved_density = point.density
    with pytest.raises(ParameterError, match="infeasible_inventory"):
        point.update(temperature=450.0, pressure=3e6, phase=eq.Phase("sample", kind="liquid", support=["benzene"]))
    assert point.success and point.result is None and point.density == saved_density
    # Clearing _compiled and property_results on transitions prevents stale-handle reuse.
    point.update(temperature=450.0, pressure=692155.28)
    assert point.success and point.SystemEnthalpy is not None and "SystemEnthalpy" in point.property_results
    assert point._compiled is not None
    point.update(temperature=450.0, pressure=692155.28, phase=eq.Discover(trial_budget=1))
    assert not point.success and point._compiled is None and point.property_results == {}
    point.update(temperature=450.0, pressure=692155.28)
    assert point.success and point.SystemEnthalpy is not None and point._compiled is not None
    point.update(temperature=450.0, pressure=3e6, phase="Liquid")
    assert point.success and point.result is None and point._compiled is None and point.property_results == {}
    assert point.density == saved_density


@pytest.mark.parametrize("case", ("C1", "C2", "C4", "ethanol", "water"))
def test_retained_fixed_state_rows(case: str, evidence: Any) -> None:
    names = {
        "Z": "compressibilityFactor",
        "lnphi": "logFugacityCoefficient",
        "pressure": "pressure",
        "isobaric_heat_capacity": "heatCapacityCp",
        "isochoric_heat_capacity": "heatCapacityCv",
        "isothermal_compressibility": "compressibility",
        "joule_thomson_coefficient": "jouleThomsonCoefficient",
        "speed_of_sound": "speedOfSound",
    }
    model = neutral_model(case)
    for rows in new_rows(case, "fixed").values():
        anchor = rows[0]
        point = StatePoint(
            model,
            temperature=float(anchor["temperature_K"]),
            density=float(anchor["density_mol_m3"]),
            fraction=tuple(map(float, anchor["x"].split())),
        )
        for row in rows:
            if row["quantity"] in names:
                value = point[names[row["quantity"]]]
                if row["component"] and value is not None:
                    value = value[int(row["component"])]
                compare_fixed(evidence, row, value)


def test_reacting_mea_compares_to_solved_phase_and_closes_entropy(evidence: Any) -> None:
    data = mea_cp()
    model = Mixture(Parameters.from_mapping(data["parameters"]), thermochemistry=decode(data["thermochemistry"]))
    source = decode(data["observations"][0]["fields"]["problem"])
    ids = model.component_ids
    feed = eq.Amounts(dict(zip(ids, source.feed.values, strict=True)))
    x = eq.feed_composition(model, feed)
    ref = source.neutral_reference
    reference = eq.NeutralReference(
        solvent=ids[ref.solvent_index],
        standard_molality_mol_per_kg=ref.standard_molality_mol_per_kg,
        solute_molality_ratios=dict(zip(ids, ref.solute_molality_ratios, strict=True)),
    )
    reactions = [
        eq.Reaction(
            dict(zip(ids, r.stoichiometry, strict=True)), name=r.name, correlation=r.correlation, reference=r.reference
        )
        for r in source.reactions
    ]
    point = StatePoint(
        model,
        feed=feed,
        temperature=298.15,
        pressure=1e5,
        phase="Liquid",
        reactions=reactions,
        neutral_reference=reference,
        row_tolerance=source.row_tolerance,
    )
    liquid = StatePoint(model, feed=feed, temperature=333.15, pressure=1e5, phase="Liquid",
                        reactions=reactions, neutral_reference=reference)
    h = liquid.SystemEnthalpy
    ph = StatePoint(model, feed=feed, pressure=1e5, enthalpy_j=h, temperature_guess=329.15,
                    reactions=reactions, neutral_reference=reference)
    original = eq.solve_equilibrium(model, eq.Problem(T=eq.Free(329.15), P=1e5, feed=feed, enthalpy_j=h,
        phases=[eq.Phase("L", kind="liquid")], reactions=reactions, neutral_reference=reference))
    assert original.success and original.temperature == pytest.approx(333.15, rel=1e-10)
    for solved in (ph.result, eq.flash(model, T=eq.Free(329.15), P=1e5, feed=feed, enthalpy_j=h,
                                      reactions=reactions, neutral_reference=reference)):
        assert solved is not None and solved.success and solved.discovery is not None
        assert solved.temperature == pytest.approx(original.temperature, rel=1e-10, abs=1e-12)
        assert solved.mole_fractions == pytest.approx(original.mole_fractions, rel=1e-10, abs=1e-12)
        assert solved.discovery.rounds[-1].no_descent_in_trial_set
    source.temperature, source.pressure = _core.FreeValue.fixed(298.15), _core.FreeValue.fixed(1e5)
    native = eq.solve_equilibrium(model, source)
    assert native.success and point.success
    assert point.phaseFraction == (1.0,) and point.fraction == tuple(native.phase_mole_fractions(0))
    assert point.result is not None and point.result.declaration is not None
    compiled = eq.compile_problem(model, point.result.declaration)
    assert point.result.identified_phase_states(compiled) == [_core.DensityBranch.Liquid]
    assert point.stateOfAggregation == ("Liquid",)
    for name, molar_name in SYSTEM_READS:
        assert check_system_read(evidence, "MEA", point, compiled, name) is not None
        assert check_system_read(evidence, "MEA", point, compiled, name, molar_name) is not None
    same(evidence, "state-point/MEA/molar-enthalpy", point.enthalpy, -279296.09, atol=0.005, rtol=0.0)
    n_eq = point.result.amounts[0]
    same(evidence, "state-point/MEA/equilibrium-moles", n_eq, 8.929778, atol=0.5e-6, rtol=0.0)
    assert point.density == native.molar_densities[0] == pytest.approx(51120.35, rel=0.0, abs=0.005)
    assert point.fraction[1] == pytest.approx(0.0333178, rel=0.0, abs=0.5e-7)
    assert x[1] == pytest.approx(0.1076684, rel=0.0, abs=0.5e-7)
    direct = model.state(298.15, rho=point.density, x=point.fraction, derived_properties=True)
    assert (
        direct.total_entropy is None
        and point.speedOfSound is None
        and point.compressibility == direct.isothermal_compressibility
    )
    for name, prop in (
        ("enthalpy", "TotalEnthalpy"),
        ("entropy", "TotalEntropy"),
        ("internalEnergy", "TotalInternalEnergy"),
        ("heatCapacityCp", "TotalIsobaricHeatCapacity"),
        ("heatCapacityCv", "TotalIsochoricHeatCapacity"),
    ):
        observable = eq.SolvedStateObservable(
            eq.SolvedStateObservableKind.PhaseProperty, 0, 0, getattr(PropertyObservable, prop)
        )
        native_value = eq.derivative(model, native, observable, "temperature_k")
        assert point.phase("L")[name] == native_value.value
        check_action(evidence, f"MEA/{name}", point.derivative((name, "L"), wrt="temperature"), native_value)
    phase = point.phase("L")
    assert direct.total_gibbs is direct.total_helmholtz is None
    for name, energy in (("gibbsEnergy", phase.enthalpy), ("helmholtzEnergy", phase.internalEnergy)):
        expected = energy - point.temperature * phase.entropy
        same(evidence, f"state-point/MEA/{name}", phase[name], expected, 1e-12, 1e-10)
        same(evidence, f"state-point/MEA/{name}/mass", phase.read(name, basis="Mass"),
             expected / phase.molecularWeight, 1e-12, 1e-10)
    for of, native_of, wrt, native_wrt in (
        (("fraction", "L", "carbamate-anion"), ("PhaseMoleFraction", "L", "carbamate-anion"),
         ("feed_amounts_mol", "carbon-dioxide"), ("feed_amounts_mol", "carbon-dioxide")),
        (("fraction", "L", "carbamate-anion"), ("PhaseMoleFraction", "L", "carbamate-anion"), "temperature", "temperature_k"),
        ("SystemEnthalpy", "SystemEnthalpy", "temperature", "temperature_k"),
        ("EquilibriumIsobaricHeatCapacity", "EquilibriumIsobaricHeatCapacity", "pressure", "pressure_pa"),
        (("density", "L"), ("PhaseMolarDensity", "L"), ("reaction_coefficients", 0, 0),
         eq.SolvedStateActionDirection(0.0, 0.0, [0.0] * len(ids), [], [[1.0, 0.0, 0.0, 0.0]] + [[0.0] * 4 for _ in reactions[1:]])),
    ):
        check_action(evidence, f"MEA/{of}/{wrt}", point.derivative(of, wrt=wrt),
                     eq.derivative(model, point.result, native_of, native_wrt))
    charged_feed = ("feed_amounts_mol", "carbamate-anion")
    refused = point.derivative("density", wrt=charged_feed)
    assert isinstance(refused, eq.SolvedStateActionResult)
    assert refused.status == eq.SolvedStateActionStatus.IonicInsertion and refused.action is None
    check_action(evidence, "MEA/charged-feed", refused, eq.derivative(model, point.result, "PhaseMolarDensity", charged_feed))
    assert point.entropy == pytest.approx(52.126859, rel=0.0, abs=0.5e-6)
    s = point.entropy
    point.update(pressure=1e5, entropy_j_per_k=s * n_eq, phase="Liquid", temperature_guess=302.15)
    assert point.result is not None
    assert point.success, point.result.message
    estimate = eq.equilibrium_numerical_estimates(model, point.result).temperature
    assert estimate.available
    same(evidence, "state-point/MEA/PS-temperature", point.temperature, 298.15, atol=estimate.absolute, rtol=0.0)
    result = point.result
    previous = point.temperature, point.pressure, point.density, point.entropy, point.phaseFraction, point.state
    for inputs, reason in (
        (dict(pressure=1e5, entropy=s, phase="Liquid", temperature_guess=302.15), "conserved total moles.*entropy_j_per_k"),
        (dict(pressure=1e5, enthalpy=point.enthalpy, phase="Liquid"), "conserved total moles.*enthalpy_j"),
        (dict(temperature=298.15, phaseFraction=0.1), "conserved total moles"),
    ):
        with pytest.raises(StatePointError, match=reason):
            point.update(**inputs)
        assert point.result is result
        assert (point.temperature, point.pressure, point.density, point.entropy, point.phaseFraction, point.state) == previous


def test_reacting_mea_bubble_point(evidence: Any) -> None:
    model = Mixture(Parameters.from_mapping(
        mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 3)), components=MEA
    ))
    feed = eq.Amounts({"carbon-dioxide": 0.3 * 9.7292821, "monoethanolamine": 9.7292821, "water": 76.9751925})
    reactions = _mea_flash(eq.Free()).reactions
    native = eq.solve_equilibrium(
        model, eq.bubble_point(liquid=eq.Phase("L", kind="liquid"), T=318.15, feed=feed, reactions=reactions)
    )
    point = StatePoint(model, temperature=318.15, phaseFraction=0.0, feed=feed, reactions=reactions)
    assert native.success and point.success and point.pressure == native.pressure
    assert point.result is not None and point.result.discovery is not None
    record = point.result.discovery
    assert record.candidate.pressure == native.pressure and record.candidate.phase_fractions == [1., 0.]
    report = record.rounds[-1]
    assert report.no_descent_in_trial_set and not report.undecided
    excluded, = [t for t in report.trials if t.evidence == "no_liquid_root"]
    assert excluded.seed == "near-pure-0" and excluded.quantities["sole_start_density_mol_m3"] > 0
    same(evidence, "state-point/MEA/bubble-pressure", record.candidate.pressure, 7427.553577761159, atol=0.0, rtol=1e-10)


def test_benzene_pair_closure(benzene: Pure, evidence: Any) -> None:
    tp = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    amount = 2.0
    feed = eq.Amounts({"benzene": amount})
    closures: dict[str, dict[str, Any]] = {
        "PH": dict(pressure=tp.pressure, enthalpy=tp.enthalpy, phase="Liquid", temperature_guess=np.int64(440)),
        "PH-total": dict(pressure=tp.pressure, enthalpy_j=amount * tp.enthalpy, phase="Liquid", temperature_guess=440.0),
        "PS": dict(pressure=tp.pressure, entropy=tp.entropy, phase="Liquid", temperature_guess=440.0),
        "UV": dict(
            internalEnergy=tp.internalEnergy, volume=1.0 / tp.density, phase="Liquid",
            temperature_guess=440.0, pressure_guess=2e6,
        ),
    }
    quality: Any = np.float32(0.3)
    sat = StatePoint(benzene, feed=feed, temperature=450.0, phaseFraction=quality)
    assert sat.result is not None
    assert sat.success, sat.result.message
    assert sat.phase("V").phaseFraction == float(quality)
    volume = sum(sat.phase(label).phaseFraction / sat.phase(label).density for label in sat.phaseLabels)
    energy = sum(sat.phase(label).phaseFraction * sat.phase(label).internalEnergy for label in sat.phaseLabels)
    closures["PQ"] = dict(pressure=sat.pressure, phaseFraction=quality, temperature_guess=440.0)
    closures["TV"] = dict(temperature=450.0, volume=volume, phase=("Liquid", "Vapor"))
    closures["UV-split"] = dict(internalEnergy=energy, volume=volume, phase=("Liquid", "Vapor"),
                               temperature_guess=440.0, pressure_guess=9e5)
    sat_errors = eq.equilibrium_numerical_estimates(benzene, sat.result)
    point = StatePoint(benzene, feed=feed)
    for pair, inputs in closures.items():
        point.update(**inputs)
        assert point.result is not None
        assert point.success, point.result.message
        fresh = StatePoint(benzene, feed=feed, **inputs)
        assert (point.temperature, point.pressure, point.phaseFraction) == (
            fresh.temperature, fresh.pressure, fresh.phaseFraction
        )
        errors = eq.equilibrium_numerical_estimates(benzene, point.result)
        split = pair in ("PQ", "TV", "UV-split")
        name = f"state-point/benzene/{pair}"
        for target, native_target in (("entropy", "entropy_j_per_mol_k"), ("volume", "volume_m3_per_mol"),
                                      ("internalEnergy", "internal_energy_j_per_mol")):
            if target in inputs:
                of = "pressure" if pair == "TV" else "temperature"
                check_action(evidence, f"benzene/{pair}/{of}/{target}", point.derivative(of, wrt=target),
                             eq.derivative(benzene, point.result, of.title(), native_target))
        assert errors.temperature.available and errors.pressure.available
        same(evidence, f"{name}/temperature", point.temperature, 450.0, atol=errors.temperature.absolute, rtol=0.0)
        pressure_allowance = errors.pressure.absolute + (sat_errors.pressure.absolute if split else 0.0)
        same(
            evidence, f"{name}/pressure", point.pressure, sat.pressure if split else tp.pressure,
            atol=pressure_allowance, rtol=0.0,
        )
        for i, (actual, expected) in enumerate(zip(point.phaseFraction, sat.phaseFraction if split else (1.0,), strict=True)):
            # The conserving feed fixes the denominator used to convert mol error to share error.
            assert errors.amounts[i].available
            allowance = errors.amounts[i].absolute + (sat_errors.amounts[i].absolute if split else 0.0)
            same(evidence, f"{name}/share-{i}", actual, expected, atol=allowance / amount, rtol=0.0)


@pytest.mark.parametrize("split", [False, True], ids=["liquid", "pure-split"])
def test_flash_input_pairs(benzene: Pure, split: bool) -> None:
    feed = eq.Amounts({"benzene": 2.0})
    tp = (StatePoint(benzene, feed=feed, temperature=450.0, phaseFraction=0.3) if split
          else StatePoint(benzene, feed=feed, temperature=450.0, pressure=3e6, phase="Liquid"))
    assert tp.success
    phase = ("Liquid", "Vapor") if split else "Liquid"
    volume = tp.volume if split else 1.0 / tp.density
    density = 1.0 / volume
    specifications: tuple[dict[str, Any], ...] = (
        dict(pressure=tp.pressure, volume=volume),
        dict(pressure=tp.pressure, density=density),
        dict(pressure=tp.pressure, internalEnergy=tp.internalEnergy),
        dict(temperature=tp.temperature, enthalpy=tp.enthalpy),
        dict(temperature=tp.temperature, entropy=tp.entropy),
        dict(temperature=tp.temperature, internalEnergy=tp.internalEnergy),
        dict(enthalpy=tp.enthalpy, entropy=tp.entropy),
    )
    point = StatePoint(benzene, feed=feed)
    for spec in specifications:
        guesses: dict[str, Any] = {}
        if "temperature" not in spec:
            guesses["temperature_guess"] = 445.0
        if "pressure" not in spec:
            guesses["pressure_guess"] = tp.pressure * 0.99
        assert not isinstance(STATE_INPUT_PAIRS[frozenset(spec)], str)
        point.update(phase=phase, **spec, **guesses)
        assert point.result is not None
        assert point.success, point.result.message
        assert point.result.declaration is not None
        compiled = eq.compile_problem(benzene, point.result.declaration)
        assert compiled.flash_pair
        assert point.temperature == pytest.approx(tp.temperature, rel=1e-10)
        assert point.pressure == pytest.approx(tp.pressure, rel=1e-10)
        assert point.phaseFraction == pytest.approx((0.7, 0.3) if split else (1.0,), rel=1e-10)
        if "density" in spec:
            dt_dv = eq.derivative(benzene, point.result, "Temperature", "volume_m3_per_mol")
            dt_drho = point.derivative("temperature", wrt="density")
            assert dt_dv.action is not None and isinstance(dt_drho, eq.SolvedStateActionResult)
            assert dt_drho.action == pytest.approx(-dt_dv.action / density**2, rel=1e-10)
        if "internalEnergy" in spec and not split:
            solved = "temperature" if "pressure" in spec else "pressure"
            denergy = tp.derivative("internalEnergy", wrt=solved)
            inverse = point.derivative(solved, wrt="internalEnergy")
            assert isinstance(denergy, PropertyActionResult) and isinstance(inverse, eq.SolvedStateActionResult)
            assert denergy.action is not None and inverse.action is not None
            assert denergy.action * inverse.action == pytest.approx(1.0, rel=1e-6)
    with pytest.raises(StatePointError, match="temperature_guess"):
        point.update(phase=phase, pressure=tp.pressure, volume=volume)


def test_tu_flash_admits_fixed_temperature_interval_endpoint(benzene: Pure) -> None:
    tp = StatePoint(benzene, temperature=1000.0, pressure=2e6, phase="Vapor")
    assert tp.success
    tu = StatePoint(benzene, temperature=1000.0, internalEnergy=tp.internalEnergy, phase="Vapor", pressure_guess=1.8e6)
    assert tu.success and tu.result is not None
    assert tu.pressure == pytest.approx(2e6, rel=1e-10)
    dp_dt = tu.derivative("pressure", wrt="temperature")
    assert isinstance(dp_dt, eq.SolvedStateActionResult)
    assert dp_dt.status == eq.SolvedStateActionStatus.ThermalBoundary


@pytest.mark.parametrize(("feed", "amount"), (
    (eq.Amounts({"benzene": 1.0}), 1.0), (eq.Amounts({"benzene": 2.0}), 2.0), (eq.MassFractions({"benzene": 1.0}), None),
), ids=("one-mol", "two-mol", "mass-fractions"))
def test_benzene_molar_enthalpy_feed_basis(benzene: Pure, feed: eq.Feed, amount: float | None, evidence: Any) -> None:
    tp = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    ph = StatePoint(benzene, feed=feed, phase="Liquid", pressure=tp.pressure, enthalpy=tp.enthalpy, temperature_guess=440.0)
    assert ph.result is not None
    assert ph.success, ph.result.message
    estimate = eq.equilibrium_numerical_estimates(benzene, ph.result).temperature
    assert estimate.available
    same(evidence, "state-point/benzene/PH-feed", ph.temperature, 450.0, atol=estimate.absolute, rtol=0.0,
         feed_kind=type(feed).__name__, fluid_amount_mol=ph.result.fluid_amount_mol)
    expected = 1.0 / benzene.parameters.molar_masses[0] if amount is None else amount
    assert ph.result.fluid_amount_mol == pytest.approx(expected, rel=SOLVED, abs=0.0)
    action = ph.derivative("temperature", wrt="enthalpy")
    assert isinstance(action, eq.SolvedStateActionResult)
    check_action(evidence, f"benzene/PH/{amount}/molar", action,
                 eq.derivative(benzene, ph.result, "Temperature", "enthalpy_j_per_mol"))
    same(evidence, f"state-point/benzene/PH/{amount}/inverse-Cp", action.action, 1.0 / tp.heatCapacityCp,
         atol=0.0, rtol=1e-10)
    if amount == 2.0:
        ph.update(phase="Liquid", pressure=tp.pressure, enthalpy_j=amount * tp.enthalpy, temperature_guess=440.0)
        assert ph.result is not None
        for wrt, native_wrt, reference in (
            ("enthalpy", "enthalpy_j", 1.0 / (amount * tp.heatCapacityCp)),
            (("feed_amounts_mol", "benzene"), ("feed_amounts_mol", "benzene"), -tp.enthalpy / (amount * tp.heatCapacityCp)),
        ):
            action = ph.derivative("temperature", wrt=wrt)
            assert isinstance(action, eq.SolvedStateActionResult)
            check_action(evidence, f"benzene/PH/{wrt}/extensive", action,
                         eq.derivative(benzene, ph.result, "Temperature", native_wrt))
            same(evidence, f"state-point/benzene/PH/{wrt}/identity", action.action, reference, atol=0.0, rtol=1e-10)


@pytest.mark.parametrize(("quality", "pressure", "temperature"), (
    (0.0, 719300.24, 365.1928), (1.0, 653144.11, 371.4233),
))
def test_quality_endpoints(aromatics: Mixture, quality: float, pressure: float, temperature: float, evidence: Any) -> None:
    feed = eq.MoleFractions({"benzene": 0.5, "toluene": 0.5})
    if quality == 0.0:
        problem = eq.bubble_point(liquid=eq.Phase("L", kind="liquid"), T=450.0, feed=feed)
    else:
        problem = eq.dew_point(vapor=eq.Phase("V", kind="vapor"), T=450.0, feed=feed)
    point = StatePoint(aromatics, feed=feed)
    for inputs, native, key, reference, allowance in (
        (dict(temperature=450.0), problem, "pressure", pressure, 0.005),
        (dict(pressure=1e5, temperature_guess=370.0), replace(problem, T=eq.Free(370.0), P=1e5),
         "temperature", temperature, 0.00005),
    ):
        pair: dict[str, Any] = dict(inputs)
        point.update(phaseFraction=quality, **pair)
        expected = eq.solve_equilibrium(aromatics, native)
        assert expected.success and point.success
        assert point[key] == getattr(expected, key)
        assert point.phaseFraction == (1.0 - quality, quality)
        assert point.result is not None and point.result.declaration is not None
        liquid, vapor = point.result.declaration.phases
        pinned, free = (vapor, liquid) if quality == 0.0 else (liquid, vapor)
        assert pinned.amount.kind == _core.AmountKind.Pinned and pinned.amount.fraction == 0.0
        assert free.amount.kind == _core.AmountKind.Free
        same(evidence, f"state-point/aromatics/Q{quality}/{key}", point[key], reference, atol=allowance, rtol=0.0)


def test_ethanol_tq_retained_saturation(evidence: Any) -> None:
    point = StatePoint(neutral_model("ethanol"), temperature=298.15, phaseFraction=0.0, pressure_guess=7972.55,
                       row_tolerance=1e-12)
    assert point.result is not None
    assert point.success, point.result.message
    assert point.result.declaration is not None
    assert point.result.declaration.pressure.value == 7972.55
    rows = new_rows("ethanol", "saturation")["ethanol-saturation-298.15"]
    for row in rows:
        if row["quantity"] in ("pressure", "rho") and row["use"] == "gate":
            value = point.pressure if row["quantity"] == "pressure" else point.phase(row["phase"][0].upper()).density
            same(evidence, f"state-point/ethanol/{row['package']}/{row['phase']}/{row['quantity']}",
                 value, float(row["value"]), atol=0.0, rtol=SOLVED)


def test_methane_ethane_tp_and_ph_retained_flash(evidence: Any) -> None:
    # The retained FeOs 0.10.1 target uses Joback's zero enthalpy at 298.15 K.
    # Joback divides its 5R/2 coefficient by the older R before converting with SI R.
    joback_r = 6.022140857 * 1.38064852
    r = GAS_CONSTANT_J_PER_MOL_K
    form = IdealPolynomial([2.5 * r * (r / joback_r)], 298.15, 0.0, 0.0)
    interval = IdealInterval(100.0, 1000.0, True, True, IdealCorrelation(form, 1e5))
    model = Mixture(neutral_model("methane_ethane").parameters,
                    thermochemistry=ThermochemistryRecord(1e5, [[interval], [interval]]))
    point = StatePoint(model, fraction=(0.5, 0.5), row_tolerance=1e-10)
    phases = ("Liquid", "Vapor")
    point.update(temperature=180.0, pressure=1e6, phase=phases)
    assert point.result is not None
    assert point.success, point.result.message
    rows = [row for row in package_rows(CASES / "2001-gross/results", "tp-flash") if float(row["temperature_K"]) == 180.0]
    assert rows
    for row in rows:
        for quantity, value in (
            ("beta_vapor", point.phase("V").phaseFraction), ("liquid_methane", point.phase("L").fraction[0]),
        ):
            same(evidence, f"state-point/methane-ethane/TP/{row['package']}/{quantity}",
                 value, float(row[quantity]), atol=0.0, rtol=SOLVED)
    rows = new_rows("methane_ethane", "ph")["methane_ethane-caloric_flash-180.0"]
    target = float(next(row["target"] for row in rows if row["package"] == "FeOs"))
    point.update(pressure=1e6, enthalpy=target, phase=phases, temperature_guess=179.0)
    assert point.result is not None
    assert point.success, point.result.message
    same(evidence, "state-point/methane-ethane/PH/temperature", point.temperature, 180.0, atol=0.0, rtol=SOLVED,
         target_enthalpy_j_per_mol=target)


def test_solid_phase_and_fluid_basis(evidence: Any) -> None:
    model, p = held(thermochemistry=halite_water_record()), halite_in_water(7.5, calorics=halite_calorics())
    native = eq.solve_equilibrium(model, p)
    point = StatePoint(
        model,
        temperature=p.T,
        pressure=p.P,
        feed=p.feed,
        phase="Liquid",
        solids=p.solids,
        neutral_reference=p.neutral_reference,
    )
    assert native.success and point.success and point.result is not None and native.solid_amounts[0] > 0.0
    assert point.result.declaration is not None
    compiled = eq.compile_problem(model, point.result.declaration)
    assert point.phaseLabels == ("L", "halite") and point.stateOfAggregation == ("Liquid", "Solid")
    assert point.phaseFraction == tuple(native.phase_fractions) == (1.0,)
    with pytest.raises(StatePointError, match="select one phase"):
        point.derivative("phaseFraction", "temperature")
    with pytest.raises(StatePointError, match="select a phase"):
        point.derivative(("phaseFraction", "halite"), "temperature")
    water = ("feed_amounts_mol", 0)
    beta = point.derivative(("phaseFraction", "L"), water)
    solid_action = point.derivative(("SolidAmount", "halite"), water)
    assert isinstance(beta, eq.SolvedStateActionResult) and isinstance(solid_action, eq.SolvedStateActionResult)
    assert beta.value == 1.0 and beta.action == pytest.approx(0.0, abs=1e-12) and solid_action.action
    assert point.solid_amounts == point.result.solid_amounts == native.solid_amounts
    assert point.solid_affinity_decades == point.result.solid_affinity_decades == native.solid_affinity_decades
    for name, molar_name in SYSTEM_READS:
        assert check_system_read(evidence, "halite", point, compiled, name) is not None
        with pytest.raises(StatePointError, match="the Mole basis counts fluid phases"):
            _ = point[molar_name]
    solid = point.phase("halite")
    assert solid.stateOfAggregation == "Solid"
    for name in ("pressure", "fraction", "phaseFraction", "enthalpy", "activity", "volume.Dpressure", "enthalpy.DmolFraction"):
        with pytest.raises(StatePointError, match=f"{name}: a stoichiometric solid"):
            _ = solid[name]
    assert point.phase("L").density == point.result.molar_densities[0]
    for name in ("solid_amounts", "solid_affinity_decades"):
        evidence.observe(f"state-point/halite/{name}", model=getattr(point, name))
    for observable in ("SolidAmount", "SolidSaturationIndex"):
        check_action(evidence, observable, point.derivative((observable, "halite"), wrt="pressure"),
                     eq.derivative(model, native, (observable, 0), "pressure_pa"))


def test_absent_solid_keeps_one_fluid_calorics(evidence: Any) -> None:
    model = held(thermochemistry=halite_water_record())
    p = halite_in_water(1.0, pressure=1e5, calorics=halite_calorics())
    point = StatePoint(model, temperature=p.T, pressure=p.P, feed=p.feed, phase="Liquid",
                       solids=p.solids, neutral_reference=p.neutral_reference)
    assert point.success and point.solid_amounts == [0.0]
    assert point.phaseLabels == ("L", "halite") and point.phaseFraction == (1.0,)
    assert point.result is not None and point.result.declaration is not None
    compiled = eq.compile_problem(model, point.result.declaration)
    assert check_system_read(evidence, "absent-halite", point, compiled, "SystemEnthalpy", "enthalpy") is not None


def test_refused_inputs_before_native_calls(benzene: Pure, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("a refused specification entered the native route")

    model = benzene
    point = StatePoint(model, temperature=450.0, density=8000.0)
    monkeypatch.setattr(eq, "solve_equilibrium", unexpected)
    monkeypatch.setattr(eq, "compile_problem", unexpected)
    monkeypatch.setattr(eq, "feed_composition", unexpected)
    monkeypatch.setattr(Pure, "state", unexpected)
    with pytest.raises(StatePointError, match="either fraction or feed"):
        StatePoint(model, fraction=(1.0,), feed=eq.Amounts({"benzene": 1.0}), temperature=450.0, density=8000.0)
    chemistry = {"reactions": (eq.Reaction({}),)}
    spec = ("phaseFraction", "temperature")
    assert admit_state_input_pair(spec, model=model, chemistry=chemistry)[:2] == STATE_INPUT_PAIRS[frozenset(spec)]
    assert admit_state_input_pair(spec[::-1], model=model, chemistry=chemistry)[:2] == admit_state_input_pair(
        spec, model=model, chemistry=chemistry
    )[:2]
    refused_pairs = (
        ("phaseFraction", "enthalpy"),
        ("phaseFraction", "entropy"),
        ("entropy", "internalEnergy"),
        ("density", "enthalpy"),
        ("density", "entropy"),
        ("phaseFraction", "density"),
    )
    assert {pair for pair, route in STATE_INPUT_PAIRS.items() if isinstance(route, str)} == {
        frozenset(pair) for pair in refused_pairs
    }
    for a, b in refused_pairs:
        pair: dict[str, Any] = {a: 1.0, b: 1.0}
        assert isinstance(STATE_INPUT_PAIRS[frozenset(pair)], str)
        with pytest.raises(StatePointError) as failure:
            StatePoint(model, phase="Liquid", **pair)
        assert a in str(failure.value) and b in str(failure.value)
    pinned = eq.Phase("L", kind="liquid", amount=eq.Pinned(0.0))
    for phase in (pinned, (pinned,), eq.Discover(trials=[pinned])):
        with pytest.raises(StatePointError, match="pinned"):
            StatePoint(model, temperature=450.0, pressure=3e6, phase=phase)
    for extra, cause in (
        ({"reactions": [eq.Reaction({})]}, "chemistry"),
        ({"neutral_reference": halite_in_water(7.5).neutral_reference}, "chemistry"),
        ({"basis": "Mass"}, "Mole basis"),
    ):
        with pytest.raises(StatePointError, match=cause):
            StatePoint(model, temperature=450.0, density=8000.0, **extra)
    for solid_pair in (
        dict(temperature=450.0, density=8000.0),
        dict(temperature=450.0, phaseFraction=0.0),
        dict(pressure=1e5, phaseFraction=0.0),
        dict(internalEnergy=1e3, volume=1e-3, phase="Liquid"),
        dict(temperature=450.0, volume=1e-3, phase=("Liquid", "Vapor")),
    ):
        with pytest.raises(StatePointError, match="solids require TP, PH or PS"):
            StatePoint(model, solids=halite_in_water(7.5).solids, **solid_pair)
    for inputs, cause in (
        (dict(temperature=450.0, phaseFraction=float("nan")), "between zero and one"),
        (dict(pressure=1e5, phaseFraction=1.1), "between zero and one"),
        (dict(temperature=450.0, phaseFraction=0.0, phase="Liquid"), "implied"),
        (dict(pressure=1e5, enthalpy=1e3, enthalpy_j=1e3, phase="Liquid"), "exactly two"),
        (dict(pressure=1e5, volume=1e-3), "temperature_guess"),
        (dict(temperature=450.0, phaseFraction=0.0, temperature_guess=440.0), "temperature is fixed"),
        (dict(temperature=450.0, density=8000.0, pressure_guess=1e5), "calculated directly"),
    ):
        with pytest.raises(StatePointError, match=cause):
            point.update(**inputs)
        assert point.temperature == 450.0 and point.density == 8000.0 and point.result is None


@pytest.mark.parametrize(("inputs", "intensive"), (
    (dict(pressure=1e5, temperature_guess=0.0), "temperature"),
    (dict(temperature=450.0, pressure_guess=float("inf")), "pressure"),
))
def test_native_guess_refusal(benzene: Pure, inputs: dict[str, Any], intensive: str) -> None:
    with pytest.raises(ParameterError, match=f"invalid {intensive} guess"):
        StatePoint(benzene, phaseFraction=0.0, **inputs)


def test_unoffered_properties(benzene: Pure) -> None:
    point = StatePoint(benzene, temperature=450.0, density=8000.0)
    for names, reason in (
        (
            "logFugacity kvalue logKvalue",
            "native",
        ),
        ("Dmass Hmass Smass Umass Qmass mass_density specific_enthalpy", "Mole basis"),
        ("enthalpyF enthalpyNF entropyF entropyNF", "missing formation reference"),
        ("enthalpy.DmolFraction", "charge"),
        ("activity activityCoefficient meanActivityCoefficient osmoticCoefficient", r"point\.reference"),
        ("viscosity thermalConductivity diffusionCoefficient surfaceTension", "transport"),
        ("excessEnthalpy pH pOH dissociationConstant flow totalFlow", "no native"),
    ):
        for name in names.split():
            with pytest.raises(StatePointError, match=reason) as failure:
                _ = point[name]
            assert name in str(failure.value)


def test_bulk_mole_mass_reads_and_aliases(evidence: Any) -> None:
    parameters = Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",))
    ideal = IdealCorrelation(IdealPolynomial([35.0, 0.01], 300.0, 1234.0, 150.0), 1e5)
    model = Pure(parameters, thermochemistry=ThermochemistryRecord(1e5, [[IdealInterval(100.0, 400.0, True, True, ideal)]]))
    point = StatePoint(model, temperature=150.0, pressure=1e6, phase="Liquid")
    phase = point.phase("L")
    state = point.state
    assert point.molecularWeight == state.molar_mass == parameters.molar_masses[0]
    for name, field, mass_field in (
        ("gibbsEnergy", "total_gibbs", "mass_total_gibbs"),
        ("gibbsFreeEnergy", "total_gibbs", "mass_total_gibbs"),
        ("helmholtzEnergy", "total_helmholtz", "mass_total_helmholtz"),
        ("helmholtzFreeEnergy", "total_helmholtz", "mass_total_helmholtz"),
        ("residualGibbsEnergy", "residual_gibbs", "mass_residual_gibbs"),
        ("density", "molar_density", "mass_density"),
        ("volume", "molar_volume", "mass_volume"),
        ("enthalpy", "total_enthalpy", "mass_total_enthalpy"),
        ("internalEnergy", "total_internal_energy", "mass_total_internal_energy"),
        ("entropy", "total_entropy", "mass_total_entropy"),
        ("heatCapacityCp", "total_isobaric_heat_capacity", "mass_total_isobaric_heat_capacity"),
        ("heatCapacityCv", "total_isochoric_heat_capacity", "mass_total_isochoric_heat_capacity"),
    ):
        molar, mass = getattr(state, field), getattr(state, mass_field)
        assert molar is not None and mass is not None
        assert point[name] == point.read(name, basis="Mole") == phase[name] == molar
        assert point.read(name, basis="Mass") == phase.read(name, basis="mass") == mass
        evidence.observe(f"state-point/bulk/{name}", molar=molar, mass=mass)
    for name, value in (
        ("pressure", 1e6), ("fugacity", state.fugacity), ("fugacityCoefficient", state.fugacity_coefficient),
        ("compressibilityFactor", state.compressibility_factor), ("speedOfSound", state.speed_of_sound),
        ("compressibility", state.isothermal_compressibility), ("isobaricExpansivity", state.isobaric_expansivity),
        ("jouleThomsonCoefficient", state.joule_thomson_coefficient), ("molecularWeight", state.molar_mass),
    ):
        assert value is not None and point.read(name, basis="Mass") == point.read(name, basis="Mole") == value
        evidence.observe(f"state-point/bulk/intensive/{name}", value=value)
    assert point.quantity("gibbsFreeEnergy", basis="Mass").m_as("J/kg") == state.mass_total_gibbs
    assert point.quantity("density", basis="Mass").m_as("kg/m**3") == state.mass_density
    with pytest.raises(StatePointError, match="Mole or Mass"):
        point.read("enthalpy", basis="volume")

    split = StatePoint(model, temperature=150.0, phaseFraction=0.25)
    assert split.success
    with pytest.raises(StatePointError, match="select a phase"):
        split.read("density", basis="Mass")
    liquid = split.phase("L")
    assert liquid.state is not None and liquid.read("density", basis="Mass") == liquid.state.mass_density
    assert split.SystemVolume is not None
    with pytest.raises(StatePointError, match="absolute feed basis"):
        split.read("SystemVolume", basis="Mass")


def check_action(evidence: Any, name: str, action: Any, native: eq.SolvedStateActionResult) -> None:
    evidence.observe(f"state-point/action/{name}", model=action.action, reference=native.action, value=action.value,
                     status=action.status.name, unit=action.unit, reason=action.diagnostic_message)
    assert (action.value, action.action, action.unit, action.status, action.diagnostic_message) == (
        native.value, native.action, native.unit, native.status, native.diagnostic_message
    )


def test_homogeneous_derivatives(aromatics: Mixture, evidence: Any) -> None:
    parameter = regression.active_parameter(aromatics.parameters, "dispersion_energy_over_k", "benzene")
    packet = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    model = Mixture(aromatics.parameters, thermochemistry=packet.select(aromatics.component_ids),
                    active_parameters=[parameter])
    x = (0.5, 0.5)
    point = StatePoint(model, fraction=x, temperature=450.0, pressure=3e6, phase="Liquid")
    for name in ("enthalpy", "entropy", "volume"):
        assert point[f"{name}.Dmoles".upper()] == getattr(point.state, f"partial_molar_{name}")
    u = point["internalEnergy.Dmoles"]
    assert u and all(value is not None for value in u)
    batch = model.states([450.0], rho=point.density, x=x, derived_properties=True)
    assert batch.partial_molar_internal_energy == [u]
    assert point.state.partial_molar_isobaric_heat_capacity is None and batch.partial_molar_isochoric_heat_capacity == [None]
    ordinary = model.counters().directional_paths
    cp, cv = point["heatCapacityCp.Dmoles"], point["heatCapacityCv.Dmoles"]
    selected = model.counters().directional_paths
    evidence.observe("state-point/partial-heat-capacities", ordinary_paths=ordinary, selected_paths=selected, cp=cp, cv=cv)
    assert ordinary == 0 < selected
    explicit = model.states([450.0], P=3e6, phase="liquid", x=x, partial_heat_capacities=True)
    assert cp and cv and all(value is not None for value in cp + cv)
    assert explicit.partial_molar_isobaric_heat_capacity == [cp]
    assert explicit.partial_molar_isochoric_heat_capacity == [cv]
    props = {
        "pressure": PropertyObservable.Pressure,
        "compressibilityFactor": PropertyObservable.CompressibilityFactor,
        "compressibility": PropertyObservable.IsothermalCompressibility,
        "isobaricExpansivity": PropertyObservable.IsobaricExpansivity,
        "speedOfSound": PropertyObservable.SpeedOfSound,
        "jouleThomsonCoefficient": PropertyObservable.JouleThomsonCoefficient,
        "enthalpy": PropertyObservable.TotalEnthalpy,
        "entropy": PropertyObservable.TotalEntropy,
        "internalEnergy": PropertyObservable.TotalInternalEnergy,
        "heatCapacityCp": PropertyObservable.TotalIsobaricHeatCapacity,
        "heatCapacityCv": PropertyObservable.TotalIsochoricHeatCapacity,
        "logFugacityCoefficient": PropertyObservable.LogFugacityCoefficient,
    }
    zero_x = (0.0, 0.0)
    unit_parameter = [ParameterActionDirection(parameter.family, parameter.indices, 1.0)]
    for name, prop in props.items():
        for wrt, direction, suffix in (
            ("temperature", PressureActionDirection(temperature=1.0, composition=zero_x), "Dtemperature"),
            ("pressure", PressureActionDirection(pressure=1.0, composition=zero_x), "Dpressure"),
            (("composition", (1.0, -1.0)), PressureActionDirection(composition=(1.0, -1.0)), None),
            (("active_parameters", parameter), PressureActionDirection(composition=zero_x, parameter=unit_parameter), None),
        ):
            expected = model.pressure_actions(450.0, 3e6, x=x, phase="liquid", anchor=point.state,
                                              observables=[prop], directions=[direction]).results
            action = point.derivative(name, wrt=wrt)
            actual = action if isinstance(action, list) else [action]
            assert [(a.value, a.action, a.status) for a in actual] == [(a.value, a.action, a.status) for a in expected]
            assert all(a.status == PropertyActionStatus.Available for a in actual)
            if suffix:
                assert point[f"{name}.{suffix}"] == ([a.action for a in expected] if len(expected) > 1 else expected[0].action)
    for wrt, prop in (("temperature", PropertyObservable.MolarVolumeTemperatureDerivative),
                      ("pressure", PropertyObservable.MolarVolumePressureDerivative)):
        partial = model.pressure_actions(450.0, 3e6, x=x, phase="liquid", anchor=point.state,
                                         observables=[prop], directions=[]).results[0]
        action = point.derivative("volume", wrt=wrt)
        assert isinstance(action, PropertyActionResult)
        assert action.value == point[f"volume.D{wrt}"] == partial.value
    dot = point["logFugacityCoefficient.Dtemperature"]
    density = point.density
    point.update(temperature=450.0, density=density)
    fixed_rho = point.derivative("logFugacityCoefficient", wrt="temperature")
    assert isinstance(fixed_rho, list) and [row.component for row in fixed_rho] == [0, 1]
    assert all(row.action != value for row, value in zip(fixed_rho, dot, strict=True))
    assert [row.action for row in fixed_rho] == [row.action for row in model.density_actions(
        450.0, density, x=x, observables=[PropertyObservable.LogFugacityCoefficient],
        directions=[DensityActionDirection(temperature=1.0, composition=zero_x)],
    ).results]
    for wrt, density_direction in (
        ("temperature", DensityActionDirection(temperature=1.0, composition=zero_x)),
        ("density", DensityActionDirection(molar_density=1.0, composition=zero_x)),
        (("composition", (1.0, -1.0)), DensityActionDirection(composition=(1.0, -1.0))),
        (("active_parameters", parameter), DensityActionDirection(composition=zero_x, parameter=unit_parameter)),
    ):
        for name in props.keys() - {"logFugacityCoefficient"}:
            partial = model.density_actions(450.0, density, x=x, observables=[props[name]], directions=[density_direction]).results[0]
            action = point.derivative(name, wrt=wrt)
            assert isinstance(action, PropertyActionResult)
            assert action.action == partial.action and action.status == partial.status == PropertyActionStatus.Available


@pytest.mark.parametrize(
    ("alias", "extensive", "molar"),
    (("enthalpy", "enthalpy_j", "enthalpy_j_per_mol"), ("entropy", "entropy_j_per_k", "entropy_j_per_mol_k")),
)
def test_explicit_molar_direction_on_extensive_target(benzene: Pure, alias: str, extensive: str, molar: str) -> None:
    tp = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    point = StatePoint(
        benzene, feed=eq.Amounts({"benzene": 2.0}), pressure=tp.pressure, phase="Liquid",
        temperature_guess=440.0, **{extensive: 2.0 * tp[alias]},
    )
    assert point.result is not None and point.success
    action = point.derivative("temperature", wrt=alias)
    assert isinstance(action, eq.SolvedStateActionResult)
    assert action.action == eq.derivative(benzene, point.result, "Temperature", extensive).action
    with pytest.raises(ParameterError, match="active target's basis") as native:
        eq.derivative(benzene, point.result, "Temperature", molar)
    with pytest.raises(ParameterError) as refusal:
        point.derivative("temperature", wrt=molar)
    assert str(refusal.value) == str(native.value)


def test_derivative_on_failed_discovery(aromatics: Mixture) -> None:
    point = StatePoint(
        aromatics, fraction=(0.5, 0.5), temperature=450.0, pressure=692155.28, phase=eq.Discover(trial_budget=1)
    )
    assert point.result is not None and not point.success and "budget" in point.result.message
    assert point.result.declaration is None and not point.phaseLabels
    record = point.result.discovery
    assert record is not None and record.candidate.success and record.declaration is None
    with pytest.raises(StatePointError, match="budget"):
        point.derivative("temperature", wrt="temperature")
    assert record.candidate.declaration is not None
    compiled = eq.compile_problem(aromatics, record.candidate.declaration)
    native = eq.derivative(aromatics, point.result, "Temperature", "temperature_k", compiled=compiled)
    assert native.status == eq.SolvedStateActionStatus.CentralSolveUnavailable and native.action is None


def test_cape_open_derivative_metadata() -> None:
    for name in (
        "heatCapacityCp.Dtemperature", "internalEnergy.Dpressure", "logFugacityCoefficient.Dpressure",
        "volume.Dmoles", "density.DmolFraction", "heatCapacityCv.Dmoles", "speedOfSound.Dtemperature",
    ):
        assert name in STATE_PROPERTY_DERIVATIVES


def test_cape_open_missing_thermochemistry() -> None:
    point = StatePoint(propane(), temperature=300.0, pressure=1e5, phase="Vapor")
    assert point["ENTHALPY.DTEMPERATURE"] is None
    action = point.phase("V").property_results["enthalpy.Dtemperature"]
    assert isinstance(action, PropertyActionResult)
    assert action.action is None and action.status == PropertyActionStatus.MissingThermochemistry


@pytest.mark.parametrize(("magnitude", "unit"), [(26.85, "degC"), (80.33, "degF")])
def test_pint_temperature_and_pressure(magnitude: float, unit: str, evidence: Any) -> None:
    pint = pytest.importorskip("pint")
    quantity = pint.get_application_registry().Quantity
    model = propane()
    plain = StatePoint(model, temperature=300.0, pressure=1e5, phase="Vapor")
    inputs = dict(temperature=quantity(magnitude, unit), pressure=quantity(1, "bar"))
    assert admit_state_input_pair(inputs, model=model, phase="Vapor") == admit_state_input_pair(
        tuple(inputs), model=model, phase="Vapor"
    )
    point = StatePoint(model, phase="Vapor", **inputs)
    for name, si in (("temperature", "K"), ("pressure", "Pa"), ("density", "mol/m**3")):
        same(evidence, f"state-point/pint/{unit}/{name}", point[name], plain[name], atol=0.0, rtol=1e-13, unit=si)
    assert point.quantity("enthalpy") is None
    assert point.phase("V").quantity("enthalpy.Dtemperature") is None
    assert point.quantity("PRESSURE").units == pint.get_application_registry().Pa
    assert point.phase("V").quantity("pressure").to("bar").magnitude == 1.0
    from decimal import Decimal
    point.update(temperature=Decimal("300.0"), pressure=Decimal("100000"), phase="Vapor")
    assert point.success and point.temperature == 300.0 and point.pressure == 1e5
    point.update(temperature=quantity(Decimal("26.85"), "degC"), pressure=quantity(Decimal("1"), "bar"), phase="Vapor")
    assert point.success and (point.temperature, point.pressure) == pytest.approx((300.0, 1e5), rel=1e-13, abs=0.0)


def test_pint_update_pairs(benzene: Pure) -> None:
    quantity = pytest.importorskip("pint").get_application_registry().Quantity
    reference = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    plain = StatePoint(benzene)
    point = StatePoint(benzene)
    for spec, units in (
        (dict(temperature=450.0, density=8000.0), dict(temperature=("K", "degC"), density=("mol/m**3", "mol/L"))),
        (dict(temperature=450.0, phaseFraction=0.3, pressure_guess=9e5),
         dict(temperature=("K", "K"), phaseFraction=("", "percent"), pressure_guess=("Pa", "bar"))),
        (dict(internalEnergy=reference.internalEnergy, volume=1 / reference.density, phase="Liquid",
              temperature_guess=440.0, pressure_guess=2e6),
         dict(internalEnergy=("J/mol", "kJ/mol"), volume=("m**3/mol", "m**3/mol"),
              temperature_guess=("K", "degC"), pressure_guess=("Pa", "bar"))),
        *(
            (dict(pressure=3e6, phase="Liquid", temperature_guess=440.0, **{name: reference[prop]}),
             dict(pressure=("Pa", "bar"), temperature_guess=("K", "degC"), **{name: (si, alternate)}))
            for name, prop, si, alternate in (
                ("enthalpy", "enthalpy", "J/mol", "kJ/mol"),
                ("entropy", "entropy", "J/(mol*K)", "kJ/(mol*K)"),
                ("enthalpy_j", "enthalpy", "J", "kJ"),
                ("entropy_j_per_k", "entropy", "J/K", "kJ/K"),
            )
        ),
    ):
        plain.update(**spec)
        point.update(**(spec | {name: quantity(spec[name], si).to(alternate) for name, (si, alternate) in units.items()}))
        assert plain.success and point.success, point.result
        assert (point.temperature, point.pressure, *point.phaseFraction) == pytest.approx(
            (plain.temperature, plain.pressure, *plain.phaseFraction), rel=1e-13, abs=0.0
        )


def test_pint_property_quantities(benzene: Pure) -> None:
    registry = pytest.importorskip("pint").get_application_registry()
    point = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    for view in (point, point.phase("L")):
        for name, unit in (
            ("temperature", "K"), ("pressure", "Pa"), ("density", "mol/m**3"),
            ("fraction", ""), ("phaseFraction", ""), ("compressibilityFactor", ""),
            ("compressibility", "1/Pa"), ("enthalpy", "J/mol"), ("entropy", "J/(mol*K)"),
            ("internalEnergy", "J/mol"), ("heatCapacityCp", "J/(mol*K)"), ("heatCapacityCv", "J/(mol*K)"),
            ("logFugacityCoefficient", ""), ("speedOfSound", "m/s"), ("jouleThomsonCoefficient", "K/Pa"),
            ("enthalpy.Dtemperature", "J/(mol*K)"), ("enthalpy.Dpressure", "J/(mol*Pa)"),
            ("entropy.Dtemperature", "J/(mol*K**2)"), ("entropy.Dpressure", "J/(mol*K*Pa)"),
            ("internalEnergy.Dtemperature", "J/(mol*K)"), ("internalEnergy.Dpressure", "J/(mol*Pa)"),
            ("heatCapacityCp.Dtemperature", "J/(mol*K**2)"), ("heatCapacityCp.Dpressure", "J/(mol*K*Pa)"),
            ("heatCapacityCv.Dtemperature", "J/(mol*K**2)"), ("heatCapacityCv.Dpressure", "J/(mol*K*Pa)"),
            ("volume.Dtemperature", "m**3/(mol*K)"), ("volume.Dpressure", "m**3/(mol*Pa)"),
            ("enthalpy.Dmoles", "J/mol"), ("entropy.Dmoles", "J/(mol*K)"), ("volume.Dmoles", "m**3/mol"),
            ("logFugacityCoefficient.Dtemperature", "1/K"), ("logFugacityCoefficient.Dpressure", "1/Pa"),
        ):
            wrapped = view.quantity(name)
            assert wrapped.units == registry.Unit(unit)
            np.testing.assert_array_equal(wrapped.magnitude, view[name])
        with pytest.raises(StatePointError, match="state: no state-point quantity unit"):
            view.quantity("state")
    point.update(pressure=point.pressure, enthalpy=point.enthalpy, temperature_guess=440.0, phase="Liquid")
    assert point.success
    for (name, molar_name), unit, molar_unit in zip(
        SYSTEM_READS, ("J", "J/K", "J", "m**3"), ("J/mol", "J/(mol*K)", "J/mol", "m**3/mol"), strict=True
    ):
        for key, expected_unit in ((name, unit), (molar_name, molar_unit)):
            wrapped = point.quantity(key)
            assert wrapped.units == registry.Unit(expected_unit)
            assert wrapped.magnitude == point[key]


def test_pint_brine_quantities() -> None:
    registry = pytest.importorskip("pint").get_application_registry()
    brine = StatePoint(held(), fraction=(1.0, 0.0, 0.0), temperature=298.15, pressure=1e5, phase="Liquid")
    for view in (brine, brine.phase("L")):
        value = view.quantity("logFugacityCoefficient")
        assert isinstance(value, tuple) and value[0] is not None and value[1:] == (None, None)
        partial = view.quantity("logFugacityCoefficient.Dpressure")
        assert partial.units == registry.Unit("1/Pa") and np.isfinite(partial.magnitude).all()
        np.testing.assert_array_equal(partial.magnitude, view["logFugacityCoefficient.Dpressure"])


def test_pint_refusals_before_native_and_state_preservation(benzene: Pure, monkeypatch: pytest.MonkeyPatch) -> None:
    pint = pytest.importorskip("pint")
    registry = pint.get_application_registry()
    quantity = registry.Quantity
    point = StatePoint(benzene, temperature=450.0, density=8000.0)
    previous = point.phase("Unknown")

    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("a refused quantity entered a native route")

    monkeypatch.setattr(eq, "solve_equilibrium", unexpected)
    monkeypatch.setattr(eq, "compile_problem", unexpected)
    monkeypatch.setattr(eq, "feed_composition", unexpected)
    monkeypatch.setattr(Pure, "state", unexpected)
    for name, unit, spec in (
        ("temperature", "K", dict(temperature=quantity(1, "bar"), density=8000.0)),
        ("density", "mol/m**3", dict(temperature=450.0, density=quantity(8000, "kg/m**3"))),
        ("enthalpy", "J/mol", dict(pressure=3e6, enthalpy=quantity(1, "J/kg"), phase="Liquid")),
        ("temperature_guess", "K", dict(pressure=3e6, phaseFraction=0.0, temperature_guess=quantity(1, "bar"))),
    ):
        for invoke in (lambda **kwargs: StatePoint(benzene, **kwargs), point.update):
            with pytest.raises(StatePointError, match=name) as failure:
                invoke(**spec)
            assert unit in str(failure.value)
            assert isinstance(failure.value.__cause__, pint.DimensionalityError)
            assert point.phase("Unknown") is previous
    with registry.context("chemistry", mw=44.0 * registry.g / registry.mol):
        with pytest.raises(StatePointError, match="density: expected.*mol/m\\*\\*3"):
            point.update(temperature=450.0, density=quantity(1.0, "kg/m**3"))
        assert point.phase("Unknown") is previous
    for value in (float("nan"), float("inf"), [8.0], np.array(8.0), np.bool_(True)):
        with pytest.raises(StatePointError, match="density: expected a finite scalar"):
            point.update(temperature=450.0, density=quantity(value, "mol/L"))
        assert point.phase("Unknown") is previous
    with pytest.raises(StatePointError, match="pressure: expected.*Pa"):
        point.update(temperature=450.0, pressure=quantity(10**400, "Pa"), phase="Liquid")
    assert point.phase("Unknown") is previous
    for bad in (True, np.bool_(True), np.array(2.0)):
        with pytest.raises(StatePointError, match="phaseFraction: expected a real number"):
            point.update(temperature=450.0, phaseFraction=bad)
        with pytest.raises(StatePointError, match="pressure: expected a real number"):
            point.update(temperature=450.0, pressure=bad, phase="Liquid")
        assert point.phase("Unknown") is previous


def test_state_point_without_pint(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "pint", None)
    point = StatePoint(propane(), temperature=np.float64(300.0), density=np.int64(500))
    assert point.success and point.density == 500.0
    with pytest.raises(StatePointError, match="install pint"):
        point.quantity("pressure")


def test_plain_state_point_does_not_import_pint() -> None:
    subprocess.run(
        [sys.executable, "-c", """
import sys
import epcsaft
import epcsaft.state_point

assert "pint" not in sys.modules
model = epcsaft.Pure(epcsaft.Parameters.from_packets(
    sys.argv[1], [("feos-gross-sadowski-2001/1", ["propane"])]
))
point = epcsaft.StatePoint(model, temperature=300.0, density=500)
point.update(temperature=300.0, pressure=1e5, phase="Vapor")
assert point.success and "pint" not in sys.modules
""", str(PACKETS)],
        check=True,
    )


def test_fixed_phase_amount_jacobian(evidence: Any) -> None:
    model = methane_ethane("methane", "ethane")
    feed = eq.Amounts({"methane": 0.3, "ethane": 0.7})
    split = StatePoint(model, feed=feed, temperature=250.0, pressure=3.75e6, phase=("Liquid", "Vapor"))
    assert split.success and split.result is not None
    liquid = split.phase("L")
    amount = split.result.amounts[0]
    assert 0 < amount < 1
    key = "logFugacityCoefficient.Dmoles"
    matrix = liquid[key]
    expected = model.log_fugacity_amount_jacobian(
        liquid.temperature, liquid.pressure, x=liquid.fraction, phase="liquid", anchor=liquid.state, amount_mol=amount,
    )
    assert matrix == [[row.action for row in column] for column in expected.jacobian]
    assert matrix[0][0] != 0.0
    evidence.observe("fixed-phase/liquid", amount_mol=amount, x=liquid.fraction, jacobian=matrix)
    point = StatePoint(model, feed=eq.Amounts({"methane": 0.6, "ethane": 1.4}),
                       temperature=180.0, pressure=3e6, phase="Liquid")
    twice = point[key][0][0]
    point.update(temperature=180.0, pressure=3e6, phase="Liquid")
    assert point.quantity(key).m_as("1/mol")[0, 0] == twice
    doubled = StatePoint(model, feed=eq.Amounts({"methane": 1.2, "ethane": 2.8}),
                         temperature=180.0, pressure=3e6, phase="Liquid")
    assert doubled[key][0][0] == pytest.approx(twice / 2, rel=1e-10, abs=0)
    evidence.observe("fixed-phase/doubled", two_mol=twice, four_mol=doubled[key][0][0])
    fraction = StatePoint(model, fraction=(0.3, 0.7), temperature=180.0, pressure=3e6, phase="Liquid")
    assert twice != 0.0 and twice == pytest.approx(fraction[key][0][0] / 2, rel=1e-10, abs=0)
    with pytest.raises(ParameterError, match="phase amount"):
        model.log_fugacity_amount_jacobian(180.0, 3e6, x=(0.3, 0.7), phase="liquid", amount_mol=0)


def test_state_point_boundary_actions(evidence: Any) -> None:
    model = neutral_model("CO2_N2")
    rows = new_rows("CO2_N2", "bubble")["CO2_N2-bubble-240.0"]
    pressure = float(next(r["value"] for r in rows if r["quantity"] == "pressure"))
    point = StatePoint(model, temperature=240., fraction=(.95, .05), phaseFraction=0., pressure_guess=pressure)
    assert point.result is not None
    kind = eq.BoundaryKind.PhaseAppears
    drop = eq.BoundaryPath(eq.SolvedStateActionDirection(0., -1., [0., 0.], []))
    event = point.boundary_actions(kind, "V", drop, [
        ("phaseFraction", "V"), ("compressibilityFactor", "L"), ("logFugacityCoefficient", "V", "nitrogen"),
    ], side=eq.BoundarySide.After).event
    assert event.before.actions is None and event.before.indicator.resolved and event.after.actions is not None
    direct = eq.boundary_actions(model, eq.BoundaryEvent(kind, "V", point.result, drop), [
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseFraction, 1),
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseCompressibilityFactor, 0),
        eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseLogFugacityCoefficient, 1, 1),
    ]).event.after.actions
    assert direct is not None
    for row, expected in zip(event.after.actions.results, direct.results, strict=True):
        assert expected.action is not None
        check_action(evidence, f"boundary/{expected.observable.kind}", row, expected)
    with pytest.raises(StatePointError, match="select one phase"):
        point.boundary_actions(kind, "V", drop, ["phaseFraction"])
    with pytest.raises(StatePointError, match="select a phase and a component"):
        point.boundary_actions(kind, "V", drop, [("logFugacityCoefficient", "L")])
    point.update(temperature=240., pressure=pressure, phase="Liquid")
    with pytest.raises(StatePointError, match="declared equilibrium"):
        point.boundary_actions(kind, "V", drop)


def test_propane_and_methane_ethane_derivatives(evidence: Any) -> None:
    base = propane()
    active = regression.active_parameter(base.parameters, "dispersion_energy_over_k", "propane")
    model = Pure(base.parameters, active_parameters=[active])
    point = StatePoint(model, temperature=300.0, phaseFraction=0.0)
    assert point.result is not None
    for direction, saturation_wrt in (("temperature", "temperature_k"), (("active_parameters", 0), ("active_parameters", 0))):
        check_action(evidence, f"propane/bubble/{direction}", point.derivative("pressure", wrt=direction),
                     eq.derivative(model, point.result, "Pressure", saturation_wrt))

    point.update(temperature=300.0, phaseFraction=0.25)
    beta = point.derivative(("phaseFraction", 1), "temperature")
    assert isinstance(beta, eq.SolvedStateActionResult) and beta.status == eq.SolvedStateActionStatus.Available
    assert beta.value == pytest.approx(0.25, rel=1e-10, abs=0) and beta.action == pytest.approx(0, abs=1e-12)

    mixture = methane_ethane("methane", "ethane")
    point = StatePoint(mixture, feed=eq.Amounts({"methane": 0.3, "ethane": 0.7}))
    for phase in (("Liquid", "Vapor"), None):
        point.update(temperature=250.0, pressure=3.75e6, phase=phase)
        assert point.result is not None and point.success
        liquid, vapor = point.phaseLabels
        for of, native_of, wrt, native_wrt in (
            (("PhaseAmount", vapor), ("PhaseAmount", vapor), ("feed_amounts_mol", "methane"), ("feed_amounts_mol", "methane")),
            (("fraction", vapor, "methane"), ("PhaseMoleFraction", vapor, "methane"), "temperature", "temperature_k"),
            (("PhaseVolume", vapor), ("PhaseVolume", vapor), "pressure", "pressure_pa"),
            (("enthalpy", vapor), eq.SolvedStateObservable(eq.SolvedStateObservableKind.PhaseProperty, 1), "temperature", "temperature_k"),
        ):
            check_action(evidence, f"methane-ethane/{of}/{wrt}", point.derivative(of, wrt=wrt),
                         eq.derivative(mixture, point.result, native_of, native_wrt))
        assert point.stateOfAggregation == ("Liquid", "Unknown" if phase is None else "Vapor")
        for label in (liquid, vapor):
            view = point.phase(label)
            if view.stateOfAggregation == "Unknown":
                with pytest.raises(StatePointError, match="Unknown phase has no pressure chart"):
                    _ = view["volume.Dpressure"]
                continue
            expected = mixture.pressure_actions(
                view.temperature, view.pressure, x=view.fraction, phase=view.stateOfAggregation.lower(), anchor=view.state,
                observables=[PropertyObservable.MolarVolumePressureDerivative], directions=[],
            ).results[0]
            assert view["volume.Dpressure"] == expected.value and expected.value is not None


def test_derivative_refusals_before_actions(benzene: Pure, monkeypatch: pytest.MonkeyPatch) -> None:
    point = StatePoint(benzene, temperature=450.0, pressure=3e6, phase="Liquid")
    density_point = StatePoint(benzene, temperature=450.0, density=point.density)
    equilibrium = StatePoint(benzene, temperature=450.0, phaseFraction=0.0)

    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("a refused derivative entered the native route")

    monkeypatch.setattr(Mixture, "pressure_actions", unexpected)
    monkeypatch.setattr(Mixture, "density_actions", unexpected)
    monkeypatch.setattr(eq, "derivative", unexpected)
    for names, reason in (
        (
            "density.DmolFraction temperature.DmolFraction pressure.DmolFraction "
            "fraction.DmolFraction phaseFraction.DmolFraction volume.DmolFraction enthalpy.DmolFraction "
            "entropy.DmolFraction internalEnergy.DmolFraction heatCapacityCp.DmolFraction heatCapacityCv.DmolFraction "
            "logFugacityCoefficient.DmolFraction compressibilityFactor.DmolFraction compressibility.DmolFraction "
            "speedOfSound.DmolFraction jouleThomsonCoefficient.DmolFraction",
            "native composition directions keep total and charge fixed",
        ),
        (
            "compressibilityFactor.Dmoles compressibility.Dmoles isobaricExpansivity.Dmoles "
            "speedOfSound.Dmoles jouleThomsonCoefficient.Dmoles",
            "no native derivative observable",
        ),
    ):
        for name in names.split():
            assert STATE_PROPERTY_DERIVATIVES[name] == (None, reason)
            with pytest.raises(StatePointError, match=reason) as failure:
                _ = point[name]
            assert name in str(failure.value)
    for name, (field, _) in STATE_PROPERTY_DERIVATIVES.items():
        if field is not None:
            with pytest.raises(StatePointError, match=STATE_DERIVATIVE_PHASE_REFUSALS["Unknown"]):
                _ = density_point[name]
            with pytest.raises(StatePointError, match=STATE_DERIVATIVE_PHASE_REFUSALS["multiple"]):
                _ = equilibrium[name]
    for name in ("phaseFraction", "compressibilityFactor", "compressibility", "isobaricExpansivity",
                 "speedOfSound", "jouleThomsonCoefficient"):
        for invalid in (name, (name, 0, 0)):
            with pytest.raises(StatePointError, match="select one phase"):
                equilibrium.derivative(invalid, wrt="temperature")
    for missing in ("logFugacityCoefficient", ("logFugacityCoefficient", 0)):
        with pytest.raises(StatePointError, match="select a phase and a component"):
            equilibrium.derivative(missing, wrt="temperature")
    for of, wrt, reason in (
        ("temperature", "phaseFraction", "no native equilibrium direction for the pinned phase fraction"),
        ("temperature", "pressure", "no native input direction on this equilibrium pair"),
        ("density", "temperature", "select a phase"),
    ):
        with pytest.raises(StatePointError, match=reason):
            equilibrium.derivative(of, wrt=wrt)
    with pytest.raises(StatePointError, match="no native derivative observable on this state pair"):
        density_point.derivative("volume", wrt="temperature")
    with pytest.raises(StatePointError, match="no native molar-volume action for this direction"):
        point.derivative("volume", wrt=("composition", (0.0,)))


def test_mutated_feed_mapping_stays_consistent_across_routes(aromatics: Mixture) -> None:
    packet = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    model = Mixture(aromatics.parameters, thermochemistry=packet.select(aromatics.component_ids))
    values = {"benzene": 2.0, "toluene": 2.0}
    point = StatePoint(model, feed=eq.Amounts(values), temperature=450.0, pressure=3e6, phase="Liquid")
    target_h = point.enthalpy
    values["benzene"] = 6.0
    point.update(temperature=450.0, pressure=3e6, phase="Liquid")
    assert point.fraction == pytest.approx((0.5, 0.5), abs=1e-15)
    point.update(pressure=3e6, enthalpy=target_h, phase="Liquid", temperature_guess=450.0)
    assert point.fraction == pytest.approx((0.5, 0.5), abs=1e-15)
    assert point.temperature == pytest.approx(450.0, rel=1e-10)


@pytest.mark.parametrize(("temperature", "expected"), [(300.0, -1200.0), (400.0, -1800.0)])
def test_declared_formation_gibbs(temperature: float, expected: float, evidence: Any) -> None:
    model = formation_binary((1200.0, 400.0), (3.0, 7.0))
    point = StatePoint(model, temperature=temperature, pressure=1e5, phase="Vapor", fraction=(0.25, 0.75))
    assert point.state.pressure_density_derivative > 0
    assert point.gibbsEnergyNF == point.gibbsEnergy
    assert point.state.caloric_on_basis(CaloricQuantity.Gibbs, CaloricBasis.Formation) == point.gibbsEnergyF
    same(evidence, f"formation/G/{temperature}/mole", point.gibbsEnergyF - point.gibbsEnergyNF, expected, 1e-12, 1e-10)
    same(evidence, f"formation/G/{temperature}/mass",
         point.read("gibbsFreeEnergyF", basis="Mass") - point.read("gibbsEnergyNF", basis="Mass"),
         expected / point.molecularWeight, 1e-12, 1e-10)


def formation_binary(dh: tuple[float | None, ...], ds: tuple[float | None, ...], *,
                     tagged: bool = True) -> Mixture:
    p = parameters([(16.04, 1.0, 3.7, 150.0), (30.07, 1.5, 3.5, 190.0)], [("k_ij", (0, 1), 0.0)])
    intervals = [[IdealInterval(200.0, 450.0, True, True, IdealCorrelation(
        IdealPolynomial([cp], 300.0, h, s), 1e5))] for cp, h, s in ((35.0, 100.0, 150.0), (50.0, 200.0, 180.0))]
    nf = CaloricBasis.NonFormation
    refs = [FormationReference(nf, nf, "manufactured species offsets", 300.0, h, s)
            for h, s in zip(dh, ds, strict=True)] if tagged else []
    return Mixture(p, thermochemistry=ThermochemistryRecord(1e5, intervals, refs))


@pytest.mark.parametrize("missing", ["enthalpy", "entropy"])
def test_formation_partial_offset_availability(missing: str, evidence: Any) -> None:
    model = formation_binary((1200.0, None if missing == "enthalpy" else 400.0),
                             (3.0, None if missing == "entropy" else 7.0))
    point = StatePoint(model, temperature=300.0, pressure=1e5, phase="Vapor", fraction=(0.25, 0.75))
    for name in (missing + "F", "gibbsEnergyF"):
        with pytest.raises(StatePointError, match=f"s1 {missing} on Formation basis: missing formation offset") as e:
            point.read(name)
        evidence.observe(f"formation/missing-{missing}/{name}", cause=str(e.value))
    other, offset = ("entropy", 6.0) if missing == "enthalpy" else ("enthalpy", 600.0)
    same(evidence, f"formation/missing-{missing}/{other}", point[other + "F"] - point[other + "NF"], offset, 1e-12, 1e-10)
    assert point.gibbsEnergyNF == point.gibbsEnergy
    evidence.observe(f"formation/missing-{missing}/gibbsNF", value=point.gibbsEnergyNF)


def test_untagged_and_outside_interval_formation_reads(evidence: Any) -> None:
    untagged = formation_binary((None, None), (None, None), tagged=False)
    point = StatePoint(untagged, temperature=300.0, pressure=1e5, phase="Vapor", fraction=(0.25, 0.75))
    assert point.gibbsEnergy == point.enthalpy - point.temperature * point.entropy
    evidence.observe("formation/untagged/ordinary", h=point.enthalpy, s=point.entropy, g=point.gibbsEnergy)
    for name, basis in (("gibbsEnergyF", "Formation"), ("gibbsEnergyNF", "NonFormation")):
        with pytest.raises(StatePointError, match=f"s0 enthalpy on {basis} basis: missing formation reference") as e:
            point.read(name)
        evidence.observe(f"formation/untagged/{name}", cause=str(e.value))
    model = formation_binary((1200.0, 400.0), (3.0, 7.0))
    outside = StatePoint(model, temperature=500.0, pressure=1e5, phase="Vapor", fraction=(0.25, 0.75))
    assert outside.gibbsEnergy is None and outside.residualGibbsEnergy == outside.state.residual_gibbs
    with pytest.raises(StatePointError, match="s0 Gibbs energy on Formation basis: temperature outside thermal interval") as e:
        _ = outside.gibbsEnergyF
    evidence.observe("formation/outside-interval", residualG=outside.residualGibbsEnergy, cause=str(e.value))
