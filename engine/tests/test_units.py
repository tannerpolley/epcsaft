"""Public physical declarations agree with the same native calls in canonical units."""

from typing import Any

import pytest

from epcsaft import (
    ActiveParameter, DensityActionDirection, Mixture, ParameterActionDirection, ParameterError, ParameterFamily,
    Parameters, PressureActionDirection, PropertyActionStatus, PropertyObservable as O, Pure, StatePoint, ad,
    equilibrium as eq, regression as reg,
)
from tests.equilibrium.test_molar_targets import benzene as benzene
from tests.equilibrium.test_solved_state_derivative import methane_ethane, propane
from tests.native_inputs import held
from tests.packets import PACKETS, parameters_json

Q: Any = pytest.importorskip("pint").UnitRegistry().Quantity


@pytest.mark.parametrize(("packet", "version", "name", "family", "unit", "factor", "wrong"), [
    ("gross-vrabec-2006", 1, "acetone", "dipole_moment", "millidebye", 1000., "debye * angstrom"),
    ("gross-2005", 1, "carbon-dioxide", "quadrupole_moment", "debye * nm", .1, "debye"),
    ("figiel-yu-held-2025", 4, "water", "sigma_term_amplitude", "nm", .1, "dimensionless"),
])
def test_polar_and_sigma_units(packet: str, version: int, name: str, family: str, unit: str,
                               factor: float, wrong: str) -> None:
    params = Parameters.from_json(parameters_json(packet, version), components=[name])
    target = ("component/water/segment_diameter/constant-plus-sum-of-exponentials/term-1/amplitude"
              if family == "sigma_term_amplitude" else name)
    active = reg.active_parameter(params, family, target)
    origin, = Pure(params, active_parameters=[active]).active_parameter_values
    targets = [(family, target, 1.)]
    bounds = (origin - .5, origin + .5)
    plain = reg.coordinate(params, targets, origin=origin, scale=.5, bounds=bounds)
    labelled = reg.coordinate(params, targets, origin=Q(origin * factor, unit), scale=Q(.5 * factor, unit),
                              bounds=(Q(bounds[0] * factor, unit), Q(bounds[1] * factor, unit)))
    expected = reg.evaluate_coordinates(params, [plain], [.5], []).physical
    assert reg.evaluate_coordinates(params, [labelled], [.5], []).physical == pytest.approx(expected)
    assert ParameterActionDirection(active.family, active.indices, Q(factor, unit)).value == pytest.approx(1.)
    with pytest.raises(ParameterError, match="scale"):
        reg.coordinate(params, targets, origin=origin, scale=Q(1., wrong), bounds=bounds)
    with pytest.raises(ParameterError, match="parameter"):
        ParameterActionDirection(active.family, active.indices, Q(1., wrong))


def test_batch_units_and_row_failures() -> None:
    model = methane_ethane("methane", "ethane")
    batch = model.states(Q([16.85, -300, 26.85], "degC"), P=Q(1, "bar"),
                         x=Q([[40, 60], [40, 60], [25, 75]], "percent"), phase="vapor")
    plain = model.states([290., -26.85, 300.], P=1e5, x=[[.4, .6], [.4, .6], [.25, .75]], phase="vapor")
    assert batch.status == plain.status and batch.molar_density == plain.molar_density
    assert batch.molar_density[1] is None and batch.molar_density[2] is not None
    x = {"ethane": Q(60, "percent"), "methane": .4}
    rows = model.states([Q(290, "K"), Q(26.85, "degC")], rho=Q([.1, .2], "mol/L"), x=x)
    assert rows.pressure == [model.state(t, rho=rho, x=[.4, .6]).pressure for t, rho in [(290, 100), (300, 200)]]
    with pytest.raises(ParameterError, match="rho"):
        model.states([290.], rho=Q([1.], "kg/m**3"), x=x)
    with pytest.raises(ParameterError, match="x"):
        model.state(290., rho=100., x=Q([.4, .6], "mol"))


def test_action_increments_and_pressure_scale() -> None:
    model = propane()
    direction = PressureActionDirection(pressure=Q(1, "bar"))
    scaled = model.pressure_actions(Q(26.85, "degC"), Q(100, "kPa"), phase="vapor", observables=[], directions=[direction])
    plain = model.pressure_actions(300., 1e5, phase="vapor", observables=[], directions=[PressureActionDirection(pressure=1.)])
    assert scaled.density_status == plain.density_status == PropertyActionStatus.Available
    assert scaled.molar_density == plain.molar_density
    assert scaled.density_action[0] == pytest.approx(1e5 * plain.density_action[0], abs=0, rel=1e-10)
    d = DensityActionDirection(Q(18, "delta_degF"), Q(.001, "mol/L"), parameter=[
        ParameterActionDirection(ParameterFamily.SigmaConstant, [0], Q(.1, "nm")),
        ParameterActionDirection(ParameterFamily.CationPairMixing, [0], Q(25, "g/mol")),
    ])
    assert (d.temperature, d.molar_density) == pytest.approx((10., 1.), abs=0, rel=1e-10)
    assert [p.value for p in d.parameter] == pytest.approx([1., .025], abs=0, rel=1e-10)
    with pytest.raises(ParameterError, match="increment"):
        PressureActionDirection(temperature=Q(1, "degC"))
    with pytest.raises(ParameterError, match="absolute"):
        model.state(Q(20, "delta_degC"), rho=10.)
    with pytest.raises(ParameterError, match="angstrom"):
        ParameterActionDirection(ParameterFamily.SigmaConstant, [0], Q(1, "K"))


def test_dense_chart_units_and_amounts() -> None:
    model = methane_ethane("methane", "ethane")
    t, rho, p, x = Q(26.85, "degC"), Q(.2, "mol/L"), Q(1, "bar"), Q([40, 60], "percent")
    obs = [O.Pressure, O.CompressibilityFactor, O.LogFugacityCoefficient, O.IsothermalCompressibility,
           O.IsobaricExpansivity, O.SpeedOfSound, O.JouleThomsonCoefficient]
    dense = model.density_derivatives(t, rho, x=x, observables=obs,
                                      axes=[DensityActionDirection(molar_density=Q(1, "mmol/L"), composition=[0, 0])])
    mapping = ad.density(model, t, rho, x=x, observables=obs)
    assert mapping.point == (300., 200., .4)
    assert [axis.unit for axis in mapping.outputs] == dense.units
    regular = ad.density(model, t, rho, x=x, observables=obs[:3])
    assert regular.jvp(regular.point, (0., 1., 0.)) == pytest.approx(
        tuple(row[0].action for row in dense.jacobian[:4]), rel=1e-10, abs=0,
    )
    assert dense.jacobian[0][0].action == pytest.approx(
        model.state(300., rho=200., x=(.4, .6)).pressure_density_derivative, abs=0, rel=1e-10,
    )
    pressure = model.pressure_derivatives(t, p, phase="vapor", x=x, observables=[O.Pressure],
                                          axes=[PressureActionDirection(pressure=Q(1, "bar"), composition=[0, 0])])
    assert pressure.jacobian[0][0].action == 1e5
    point = StatePoint(model, temperature=180., pressure=3e6, phase="Liquid",
                       feed=eq.Amounts({"methane": .6, "ethane": 1.4}))
    matrix = model.log_fugacity_amount_jacobian(Q(180, "K"), Q(30, "bar"), phase="liquid",
                                               x=point.fraction, anchor=point.state, amount_mol=Q(2000, "mmol"))
    assert point.quantity("logFugacityCoefficient.Dmoles").m_as("1/mol").tolist() == [
        [entry.action for entry in row] for row in matrix.jacobian
    ]
    with pytest.raises(ParameterError, match="amount_mol"):
        model.log_fugacity_amount_jacobian(t, p, phase="vapor", x=x, amount_mol=Q(1, "kg"))


def test_factor_and_snapshot_units() -> None:
    model = methane_ethane("methane", "ethane")
    t, p, x = Q(26.85, "degC"), Q(1, "bar"), Q([40, 60], "percent")
    scaled = model.thermodynamic_factor(t, p, x=x, phase="vapor", dependent="ethane", amount_mol=Q(2, "mol"))
    plain = model.thermodynamic_factor(300., 1e5, x=[.4, .6], phase="vapor", dependent="ethane", amount_mol=2)
    assert scaled.gamma == plain.gamma and plain.gamma[0][0] is not None
    with pytest.raises(ParameterError, match="amount_mol"):
        model.thermodynamic_factor(t, p, x=x, phase="vapor", dependent="ethane", amount_mol=Q(2, "kg"))
    donor = eq.PhaseSnapshot(T=t, P=p, kind="vapor", x=x, amount_mol=Q(2000, "mmol"))
    receiver = eq.PhaseSnapshot(T=300., P=1e5, kind="vapor", x=[.4, .6])
    force = eq.phase_transfer_driving_force(model, donor, receiver, {"methane": 1.})
    assert force.status == eq.DrivingForceStatus.Available and force.affinity_over_rt == 0.


def test_partial_caloric_exports(benzene: Pure) -> None:
    batch = benzene.states(Q([176.85], "degC"), P=Q(30, "bar"), phase="liquid", partial_heat_capacities=True)
    state = benzene.state(450., P=3e6, phase="liquid", partial_heat_capacities=True)
    arrays = batch.to_numpy()
    for name, unit in (("internal_energy", "J/mol"), ("isobaric_heat_capacity", "J/(mol*K)"),
                       ("isochoric_heat_capacity", "J/(mol*K)")):
        field = f"partial_molar_{name}"
        assert arrays["attrs"]["units"][field] == unit
        assert arrays[field].tolist() == [getattr(state, field)]


def test_solved_action_converts_only_labelled_parameter_increments() -> None:
    families = [ParameterFamily.TemperatureLawCoefficient, ParameterFamily.SigmaConstant]
    direction = eq.SolvedStateActionDirection(
        0., 0., [0.], [0., Q(1., "nm")], parameter_families=families, volume_m3_per_mol=Q(2., "L/mol"),
    )
    assert direction.active_parameters == [0., 10.]
    assert direction.volume_m3_per_mol == pytest.approx(.002, abs=0, rel=1e-10)
    assert direction.volume_m3 == 0.
    with pytest.raises(ParameterError, match="angstrom"):
        eq.SolvedStateActionDirection(0., 0., [0.], [0., Q(0., "K")], parameter_families=families)


def test_solved_density_action_uses_temperature_law_slots() -> None:
    from tests.regression.test_temperature_laws import X, _document

    params = Parameters.from_mapping(_document())
    active = [reg.active_parameter(params, "temperature_law_coefficient", f"manufactured/k01/a{i}") for i in (0, 1)]
    model = Mixture(params, active_parameters=active)
    pressure = model.state(320., rho=100., x=X).pressure
    result = eq.solve_equilibrium(model, eq.Problem(T=320., P=pressure, feed=eq.Amounts(X), phases=[eq.Phase("V", kind="vapor")]))
    assert result.success, result.message
    direction = eq.SolvedStateActionDirection
    plain = eq.derivative(model, result, "PhaseMolarDensity", direction(0., 0., [0., 0.], [0., .001]))
    labelled = direction(0., 0., [0., 0.], [0., Q(1., "1/kK")], parameter_descriptors=active, parameters=params)
    converted = eq.derivative(model, result, "PhaseMolarDensity", labelled)
    assert converted.status == plain.status == eq.SolvedStateActionStatus.Available
    assert plain.action is not None and plain.action != 0.
    assert converted.action == plain.action

    with pytest.raises(ParameterError, match="kelvin"):
        direction(0., 0., [0., 0.], [0., Q(.001, "K")], parameter_descriptors=active, parameters=params)
    with pytest.raises(ParameterError, match="parameter_descriptors"):
        direction(0., 0., [0., 0.], [Q(.001, "1/K")], parameters=params)
    with pytest.raises(ParameterError, match="one declared unit"):
        direction(0., 0., [0., 0.], [0., Q(.001, "1/K")], parameter_descriptors=active)
    with pytest.raises(ParameterError, match="one declared unit"):
        direction(0., 0., [0., 0.], [Q(.001, "1/K")], parameters=params, parameter_families=[active[1].family])
    tied = ActiveParameter(active[0].family, active[0].indices + active[1].indices)
    with pytest.raises(ParameterError, match="one declared unit"):
        direction(0., 0., [0., 0.], [Q(.001, "1/K")], parameters=params, parameter_descriptors=[tied])
    with pytest.raises(ParameterError, match="either"):
        direction(0., 0., [0., 0.], [Q(.001, "1/K")], parameters=params,
                  parameter_descriptors=[active[1]], parameter_families=[ParameterFamily.SigmaConstant])
    with pytest.raises(ParameterError, match="one descriptor"):
        direction(0., 0., [0., 0.], [Q(.001, "1/K")], parameters=params, parameter_descriptors=active)


def test_henry_background_and_sechenov_formula_units() -> None:
    ids = ("water", "ethanol", "isobutanol", "sodium-cation", "chloride-anion")
    model = Mixture.from_names(ids, packet="khudaida-2026-figure-2-electrolyte-lle/7", root=PACKETS)
    ref = model.reference(293.15, 1e5, solvent_fractions=(.9, .1, 0, 0, 0), ions=ids[3:], stoichiometry=(1, 1))
    probe = ["isobutanol"]
    plain, = ref.henry_constants(solutes=probe, background=(.88, .1, 0, .01, .01))
    labelled, = ref.henry_constants(solutes=probe, background=Q([88, 10, 0, 1, 1], "percent"))
    assert plain.henry_constant_px is not None and labelled.henry_constant_px == plain.henry_constant_px
    expected, = ref.sechenov(solutes=probe, molality=.8)
    converted, = ref.sechenov(solutes=probe, molality=Q(800, "mmol/kg"))
    assert expected.coefficient is not None and converted.coefficient == expected.coefficient
    with pytest.raises(ParameterError, match="background"):
        ref.henry_constants(solutes=probe, background=Q([.88, .1, 0, .01, .01], "mol"))
    with pytest.raises(ParameterError, match="molality"):
        ref.sechenov(solutes=probe, molality=Q(.8, "mol/L"))


def test_osmotic_pressure_composition_units() -> None:
    from tests.native_inputs import associating_binary

    ref = Mixture(associating_binary()).reference(298.15, 5e7, solvent_fractions=(0., 1.))
    plain = ref.osmotic_pressure(x=(.95, .05), solvent="s0")
    x = Q([95, 5], "%")
    assert plain.value is not None
    assert ref.osmotic_pressure(x=x, solvent="s0").value == pytest.approx(plain.value, rel=1e-10)
    assert plain.osmotic_pressure_constant_volume is not None
    assert ref.osmotic_pressure_constant_volume(x=x, solvent="s0") == pytest.approx(
        plain.osmotic_pressure_constant_volume, rel=1e-10)
    for read in (ref.osmotic_pressure, ref.osmotic_pressure_constant_volume):
        with pytest.raises(ParameterError, match="x"):
            read(x=Q([.95, .05], "s"), solvent="s0")


def test_reference_and_mass_conversion() -> None:
    model = held()
    ions = ("sodium-cation", "chloride-anion")
    salt = eq.Molalities.from_salts(model, {"NaCl": (dict.fromkeys(ions, 1), Q(500, "mmol/kg"))},
                                   solvent="water", solvent_mass_kg=Q(2000, "g"))
    expected = eq.Amounts({"water": 2 / .01801528, **dict.fromkeys(ions, 1.)})
    mass = eq.Amounts({"water": Q(2000, "g"), **dict.fromkeys(ions, Q(1000, "mmol"))})
    assert eq.feed_composition(model, salt) == eq.feed_composition(model, mass) == eq.feed_composition(model, expected)
    with pytest.raises(ParameterError, match="molar mass"):
        eq.feed_composition(model, eq.Amounts({"sodium-cation": Q(23, "g")}))
    ref = model.reference(Q(25, "degC"), Q(1, "bar"), solvent_fractions=Q([100, 0, 0], "%"), ions=ions, stoichiometry=(1, 1))
    plain = model.reference(298.15, 1e5, solvent_fractions=[1., 0., 0.], ions=ions, stoichiometry=(1, 1))
    assert (ref.T, ref.P) == (298.15, 1e5)
    assert ref.activity(Q(500, "mmol/kg")).osmotic_coefficient == plain.activity(.5).osmotic_coefficient
    with pytest.raises(ParameterError, match="mol/kg"):
        ref.activity(Q(1, "mol/L"))


def test_energy_basis_and_solved_action(benzene: Pure) -> None:
    state = benzene.state(450., P=3e6, phase="liquid")
    h, cp = state.total_enthalpy, state.total_isobaric_heat_capacity
    assert h is not None and cp is not None
    problem = eq.Problem(T=eq.Free(Q(166.85, "degC")), P=Q(30, "bar"), feed=eq.Amounts({"benzene": Q(2e3, "mmol")}),
                         phases=[eq.Phase("L", kind="liquid")], enthalpy_j=Q(2*h/1000, "kJ"))
    result = eq.solve_equilibrium(benzene, problem)
    assert result.success and result.temperature == pytest.approx(450, abs=0, rel=1e-10)
    direction = eq.SolvedStateActionDirection(0, 0, Q([0], "mol"), [], enthalpy_j=Q(1, "kJ"))
    action = eq.derivative(benzene, result, "Temperature", direction)
    assert action.action == pytest.approx(1000/(2*cp), abs=0, rel=1e-10)
    problem.enthalpy_j = Q(h, "J/mol")
    with pytest.raises(ParameterError, match="enthalpy_j"):
        eq.compile_problem(benzene, problem)
    problem.enthalpy_j, problem.enthalpy_j_per_mol = None, Q(h/1000, "kJ/mol")
    molar = eq.solve_equilibrium(benzene, problem)
    assert molar.success and molar.temperature == pytest.approx(450, abs=0, rel=1e-10)


def test_fit_observations_and_uncertainty() -> None:
    params = propane().parameters
    row = reg.density(params, Q(26.85, "degC"), Q(1, "bar"), {"propane": 1.}, phase="vapor",
                      observed=Q(.04, "mol/L"), scale=Q(2, "mmol/L"), form="difference", mass_basis=False)
    assert (row.temperature, row.pressure, row.observed, row.scale) == pytest.approx((300., 1e5, 40., 2.), abs=0, rel=1e-10)
    temp = reg.measured_input(params, "temperature", sigma=Q(1.8, "delta_degF"),
                              bounds=(Q(0, "degC"), Q(100, "degC")), unit="K")
    assert (temp.lower, temp.upper, temp.sigma) == (273.15, 373.15, 1.)
    uncertainty = reg.measurement_uncertainty([row], output_sigma=[Q(.002, "mol/L")],
        groups=[reg.measurement_group(params, [0], [temp])],
        covariance=[Q(4e-6, "(mol/L)**2"), Q(1, "K*mmol/L"), Q(1, "K*mmol/L"), Q(1, "K**2")])
    assert uncertainty.output_sigma == pytest.approx([2.], abs=0, rel=1e-10)
    assert uncertainty.covariance == pytest.approx([4., 1., 1., 1.], abs=0, rel=1e-10)
    with pytest.raises(ParameterError, match="output_sigma"):
        reg.measurement_uncertainty([row], output_sigma=[Q(1, "kg/m**3")])
    coord = reg.coordinate(params, [("segment_diameter", "propane", 1.)], origin=Q(.37, "nm"),
                           scale=Q(10, "pm"), bounds=(Q(.3, "nm"), Q(.4, "nm")))
    assert (coord.origin, coord.scale, coord.lower, coord.upper) == pytest.approx((3.7, .1, 3., 4.), abs=0, rel=1e-10)


@pytest.mark.parametrize(("declare", "unit", "factor"), [
    (reg.second_virial, "L/mol", 1e-3),
    (reg.third_virial, "L**2/mol**2", 1e-6),
])
def test_virial_units(declare: Any, unit: str, factor: float) -> None:
    model = propane()
    params = model.parameters
    plain = declare(params, 300., {"propane": 1.}, observed=2 * factor, scale=factor, form="difference")
    row = declare(params, Q(26.85, "degC"), {"propane": Q(100, "percent")},
                  observed=Q(2, unit), scale=Q(1, unit), form="difference")
    assert row.temperature == plain.temperature and row.composition == plain.composition
    assert (row.observed, row.scale) == pytest.approx((plain.observed, plain.scale), abs=0, rel=1e-10)
    assert reg.predict(model, row).residual == pytest.approx(reg.predict(model, plain).residual, abs=0, rel=1e-10)
    sigma = Q(3, unit)
    errors = reg.measurement_uncertainty([row], output_sigma=[sigma], covariance=[sigma**2])
    assert errors.output_sigma == pytest.approx([3 * factor], abs=0, rel=1e-10)
    assert errors.covariance == pytest.approx([9 * factor**2], abs=0, rel=1e-10)
    with pytest.raises(ParameterError, match="observed"):
        declare(params, 300., {"propane": 1.}, observed=Q(1, "Pa"), scale=1., form="difference")
    with pytest.raises(ParameterError, match="covariance"):
        reg.measurement_uncertainty([row], output_sigma=[sigma], covariance=[sigma])


def test_parameter_unit_depends_on_temperature_law_power() -> None:
    from tests.regression.test_temperature_laws import _document

    params = Parameters.from_mapping(_document())
    family = ParameterFamily.TemperatureLawCoefficient
    intercept = "manufactured/k01/a0"
    base = reg.active_parameter(params, "temperature_law_coefficient", intercept).indices
    assert ParameterActionDirection(family, base, Q(50, "%"), parameters=params).value == .5
    coord = reg.coordinate(params, [("temperature_law_coefficient", intercept, 1.)],
                           origin=Q(-5.2, "%"), scale=Q(1, "%"))
    assert (coord.origin, coord.scale) == pytest.approx((-.052, .01), abs=0, rel=1e-10)
    slots = reg.active_parameter(params, "temperature_law_coefficient", "manufactured/k01/a1").indices
    slope = ParameterActionDirection(family, slots, Q(1, "1/delta_degF"), parameters=params)
    assert slope.value == pytest.approx(1.8, abs=0, rel=1e-10)
    with pytest.raises(ParameterError, match="kelvin"):
        ParameterActionDirection(family, slots, Q(1, "K"), parameters=params)


def test_apparent_formula_amount_units() -> None:
    ref = held().reference(298.15, 1e5, solvent_fractions=(1., 0., 0.),
                           ions=("sodium-cation", "chloride-anion"), stoichiometry=(1, 1))
    background = (50., 0., 0.)
    plain = ref.apparent_properties(background_moles=background, increment_mol=.5, final_increment_mol=.25)
    labelled = ref.apparent_properties(background_moles=Q([50000, 0, 0], "mmol"),
                                       increment_mol=Q(500, "mmol"), final_increment_mol=Q(250, "mmol"))
    assert plain.volume.value is not None and labelled.volume.value == plain.volume.value
    assert plain.dilution_enthalpy is not None and labelled.dilution_enthalpy is not None
    assert plain.dilution_enthalpy.value is not None and labelled.dilution_enthalpy.value == plain.dilution_enthalpy.value
    with pytest.raises(ParameterError, match="background_moles"):
        ref.apparent_properties(background_moles=Q(background, "kg"), increment_mol=.5)
    with pytest.raises(ParameterError, match="increment_mol"):
        ref.apparent_properties(background_moles=background, increment_mol=Q(50, "%"))
    with pytest.raises(ParameterError, match="final_increment_mol"):
        ref.apparent_properties(background_moles=background, increment_mol=.5, final_increment_mol=Q(25, "%"))


def test_aqueous_ph_units() -> None:
    from tests.native_inputs import mea_mapping

    ids = ("water", "hydronium-cation", "hydroxide-anion")
    inputs = mea_mapping(parameters_json("mea-co2-h2o-nine-species-estimation", 4))
    model = Mixture(Parameters.from_mapping(inputs, components=ids))
    ref = model.reference(313.15, 1e5, solvent_fractions=(1., 0., 0.), ions=ids[1:], stoichiometry=(1, 1))
    spec = dict(hydrogen_ion=ids[1], aqueous_solvent=ids[0], gauge="eos")
    x = (0.99996, 0.00002, 0.00002)
    plain = ref.aqueous_ph(x=x, standard_molality=1., **spec)
    labelled = ref.aqueous_ph(x=Q([99.996, .002, .002], "%"), standard_molality=Q(1000, "mmol/kg"), **spec)
    assert plain.ph is not None and labelled.ph == pytest.approx(plain.ph, rel=1e-10)
    with pytest.raises(ParameterError, match="standard_molality"):
        ref.aqueous_ph(x=x, standard_molality=Q(100, "%"), **spec)
    with pytest.raises(ParameterError, match="x"):
        ref.aqueous_ph(x=Q(x, "s"), standard_molality=1., **spec)
