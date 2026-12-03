"""Check named SI quantities against their native route and retained independent values."""

from typing import Any

import pytest

from epcsaft import (
    Mixture,
    ParameterError,
    Parameters,
    PropertyObservable,
    Pure,
    StatePoint,
    StatePointError,
    ThermochemistryPacket,
    _core,
    equilibrium as eq,
)
from tests.eos.test_neutral_properties import compare_fixed, neutral_model, new_rows
from tests.equilibrium.test_molar_targets import benzene as benzene
from tests.native_inputs import decode, halite_calorics, halite_in_water, halite_water_record, held, mea_cp
from tests.packets import PACKETS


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
    benzene: Pure, T: float, P: float, phase: str, returned: str, mismatch: bool, roots: int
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
        assert dv is not None and point.compressibility / point.density == pytest.approx(-dv, rel=1e-10, abs=0.0)


@pytest.fixture(scope="module")
def aromatics() -> Mixture:
    packet = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-hda-species/1/parameters/nasa9-records.json")
    return Mixture(
        Parameters.from_packets(
            PACKETS, [("feos-gross-sadowski-2001/1", ("benzene", "toluene"))], k_ij={("benzene", "toluene"): 0.0}
        ),
        thermochemistry=packet.select(["benzene", "toluene"]),
    )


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
    assert point.stateOfAggregation == (("Liquid", "Vapor") if isinstance(phases, tuple) else ("Unknown", "Unknown"))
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
    with pytest.raises(ParameterError, match="infeasible_inventory"):
        point.update(temperature=450.0, pressure=3e6, phase=eq.Phase("sample", kind="liquid", support=["benzene"]))
    assert point.result is not None and not point.success
    point.update(temperature=450.0, pressure=3e6, phase="Liquid")
    assert point.success and point.result is None
    saved_density = point.density
    with pytest.raises(ParameterError, match="infeasible_inventory"):
        point.update(temperature=450.0, pressure=3e6, phase=eq.Phase("sample", kind="liquid", support=["benzene"]))
    assert point.success and point.density == saved_density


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


def test_reacting_mea_compares_to_solved_phase() -> None:
    data = mea_cp()
    model = Mixture(Parameters.from_mapping(data["parameters"]), thermochemistry=decode(data["thermochemistry"]))
    source = decode(data["observations"][0]["fields"]["problem"])
    ids = model.component_ids
    x = eq.feed_composition(model, eq.Amounts(dict(zip(ids, source.feed.values, strict=True))))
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
        fraction=x,
        temperature=298.15,
        pressure=1e5,
        phase="Liquid",
        reactions=reactions,
        neutral_reference=reference,
        row_tolerance=source.row_tolerance,
    )
    source.temperature, source.pressure = _core.FreeValue.fixed(298.15), _core.FreeValue.fixed(1e5)
    source.feed = eq.MoleFractions(dict(zip(ids, x, strict=True)))._native(model)
    native = eq.solve_equilibrium(model, source)
    assert native.success and point.success
    assert point.phaseFraction == (1.0,) and point.fraction == tuple(native.phase_mole_fractions(0))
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
        assert point[name] == native_value.value
    assert point.entropy == pytest.approx(52.126859, rel=0.0, abs=0.5e-6)


def test_solid_phase_and_fluid_basis() -> None:
    model, p = held(thermochemistry=halite_water_record()), halite_in_water(7.5, calorics=halite_calorics())
    assert p.feed is not None
    x = eq.feed_composition(model, p.feed)
    point = StatePoint(
        model,
        temperature=p.T,
        pressure=p.P,
        fraction=x,
        phase="Liquid",
        solids=p.solids,
        neutral_reference=p.neutral_reference,
    )
    assert point.success and point.result is not None and point.result.solid_amounts[0] > 0.0
    assert point.stateOfAggregation == ("Liquid", "Solid") and point.phaseFraction == (1.0,)
    for name in ("enthalpy", "entropy", "internalEnergy", "volume"):
        with pytest.raises(StatePointError, match="Mole basis counts fluid phases"):
            _ = point[name]
    with pytest.raises(StatePointError, match="stoichiometric solid"):
        _ = point.phase("halite").pressure
    assert point.phase("L").density == point.result.molar_densities[0]
    assert point.SystemEnthalpy is not None
    assert point.SystemEnthalpy == eq.derivative(model, point.result, "SystemEnthalpy", "temperature_k").value


def test_refused_inputs_before_native_calls(benzene: Pure, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*args: Any, **kwargs: Any) -> Any:
        pytest.fail("a refused specification entered the native route")

    model = benzene
    monkeypatch.setattr(eq, "solve_equilibrium", unexpected)
    monkeypatch.setattr(eq, "feed_composition", unexpected)
    monkeypatch.setattr(Pure, "state", unexpected)
    for a, b in (
        ("temperature", "enthalpy"),
        ("temperature", "entropy"),
        ("enthalpy", "entropy"),
        ("phaseFraction", "enthalpy"),
        ("phaseFraction", "entropy"),
        ("temperature", "internalEnergy"),
        ("pressure", "internalEnergy"),
        ("entropy", "internalEnergy"),
        ("pressure", "density"),
        ("density", "enthalpy"),
        ("density", "entropy"),
        ("phaseFraction", "density"),
    ):
        pair: dict[str, Any] = {a: 1.0, b: 1.0}
        with pytest.raises(StatePointError) as failure:
            StatePoint(model, **pair)
        assert a in str(failure.value) and b in str(failure.value)
    pinned = eq.Phase("L", kind="liquid", amount=eq.Pinned(0.0))
    for phase in (pinned, (pinned,), eq.Discover(trials=[pinned])):
        with pytest.raises(StatePointError, match="pinned"):
            StatePoint(model, temperature=450.0, pressure=3e6, phase=phase)
    for extra, cause in (
        ({"reactions": [eq.Reaction({})]}, "chemistry"),
        ({"basis": "Mass"}, "Mole basis"),
        ({"solids": halite_in_water(7.5).solids}, "solids require"),
    ):
        with pytest.raises(StatePointError, match=cause):
            StatePoint(model, temperature=450.0, density=8000.0, **extra)


def test_unoffered_properties(benzene: Pure) -> None:
    point = StatePoint(benzene, temperature=450.0, density=8000.0)
    for names, reason in (
        (
            "gibbsEnergy helmholtzEnergy fugacity fugacityCoefficient logFugacity kvalue logKvalue molecularWeight volume",
            "native",
        ),
        ("Dmass Hmass Smass Umass Qmass mass_density specific_enthalpy", "Mole basis"),
        ("enthalpyF enthalpyNF entropyF entropyNF", "formation"),
        ("enthalpy.DmolFraction logFugacityCoefficient.Dmoles", "charge"),
        ("activity activityCoefficient meanActivityCoefficient osmoticCoefficient", "Reference"),
        ("viscosity thermalConductivity diffusionCoefficient surfaceTension", "transport"),
        ("excessEnthalpy pH pOH dissociationConstant flow totalFlow", "no native"),
    ):
        for name in names.split():
            with pytest.raises(StatePointError, match=reason) as failure:
                _ = point[name]
            assert name in str(failure.value)
