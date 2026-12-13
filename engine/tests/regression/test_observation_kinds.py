"""Public declarations and numerical falsifiers for regression observation kinds."""
from dataclasses import replace
from math import exp, isfinite, log
from struct import pack
from sys import float_info
from typing import Any

import pytest

from epcsaft import Mixture, ParameterError, Parameters, Pure, _core
from epcsaft import regression as reg
from epcsaft.equilibrium import Amounts, CriticalDeclaration, Free, Phase, Pinned, Problem, Reaction, ReactionLogPolynomial, solve_equilibrium
from tests.native_inputs import ETHANE, HALITE_LN_K, HALITE_PARAMETERS, HALITE_T, aqueous_electrolyte, halite_in_water, held_parameters, p3_forms, parameters as synthetic_parameters, record
from tests.packets import parameters_json

STATUS = reg.ObservationStatus
CRITICAL_KINDS = ("critical_temperature", "critical_pressure", "critical_density")


def row(parameters: Parameters, kind: str, problem: Problem, **selectors: Any) -> reg.Observation:
    return reg.observation(parameters, kind, problem, observed=0.0, form="difference", scale=1.0, **selectors)


def available(model: Pure | Mixture, item: reg.Observation) -> float:
    prediction = reg.predict(model, item)
    assert prediction.status == STATUS.Available and prediction.value is not None, prediction.message
    return prediction.value


def critical(component: str, T: float, P: float, rho: float) -> Problem:
    seed = CriticalDeclaration()
    seed.density_guess_mol_per_m3 = rho
    return Problem(T=Free(T), P=Free(P), phases=[Phase("F", kind="liquid")],
                   feed=Amounts({component: 1.0}), critical=seed, row_tolerance=1e-11)


def saturation(component: str, T: float | Free, P: float | Free) -> Problem:
    return Problem(T=T, P=P, phases=[Phase("L", kind="liquid"), Phase("V", kind="vapor", amount=Pinned(0))],
                   feed=Amounts({component: 1.0}))


def check_columns(evidence: Any, label: str, parameters: Parameters, rows: list[reg.Observation],
                  coordinates: list[reg.Coordinate], thermal: Any = None,
                  calibration_laws: dict[str, reg.ReactionLogPolynomial] | None = None) -> None:
    size = len(coordinates)

    def point(k: int, h: float) -> reg.ObservationEvaluation:
        optimizer = [0.0] * size
        optimizer[k] = h
        result = reg.differentiate(parameters, coordinates, rows, optimizer=optimizer, thermochemistry=thermal,
                                   calibration_laws=calibration_laws)
        assert isinstance(result, reg.ObservationEvaluation)
        assert result.statuses == [STATUS.Available] * len(rows), result.statuses
        return result

    center = point(0, 0.0)
    step = 5e-3
    for k in range(size):
        plus, minus, fine_plus, fine_minus = (point(k, h).predictions for h in (step, -step, step / 2, -step / 2))
        for i, (p, m, pf, mf) in enumerate(zip(plus, minus, fine_plus, fine_minus, strict=True)):
            coarse, fine = (p - m) / (2 * step), (pf - mf) / step
            richardson = (4 * fine - coarse) / 3
            exact = center.optimizer_gradient[i * size + k]
            # Propagate unit rounding of the four values through the two stencils.
            rounding = float_info.epsilon * (4 * (abs(pf) + abs(mf)) + (abs(p) + abs(m)) / 2) / (3 * step)
            difference = abs(exact - richardson)
            tolerance = 1e-7 * abs(exact) + 16 * rounding
            evidence.observe(f"{label}/row-{i}/column-{k}", native=exact, richardson=richardson,
                             difference=difference, limit=tolerance,
                             relative_error=difference / abs(exact) if exact else None)
            assert difference <= tolerance


def recovered(evidence: Any, label: str, parameters: Parameters, rows: list[reg.Observation],
              coordinate: reg.Coordinate, thermal: Any = None) -> None:
    observations = _core.observations_at(parameters._native, [coordinate], [0.0], [], rows, [0.0] * len(rows), thermal)
    runs = []
    for workers in (1, 2):
        fit, = reg.fit(parameters, [coordinate], observations, starts=[[0.2]], thermochemistry=thermal,
                       controls=reg.FitControls(maximum_iterations=50, maximum_elapsed_time_seconds=60, workers=workers))
        assert fit.usable and fit.status == "converged", (fit.status, fit.message)
        assert fit.rank_records[0].rank == fit.rank_records[0].dimension == 1
        expected = coordinate.origin
        actual = fit.physical[0]
        evidence.observe(f"{label}/workers-{workers}", physical=actual, reference=expected, optimizer=fit.optimizer,
                         cost=fit.final_cost, iterations=fit.iterations, jacobians=fit.jacobian_evaluations)
        assert actual == pytest.approx(expected, rel=1e-6, abs=0)
        arrays = (fit.optimizer, fit.physical, fit.predictions, fit.residuals, fit.weighted_residuals, fit.objective_gradient,
                  fit.physical_jacobian, fit.optimizer_jacobian, fit.iteration_costs, fit.robust_weights,
                  fit.covariance.optimizer, fit.covariance.physical, fit.covariance.sandwich_optimizer,
                  fit.covariance.sandwich_physical)
        scalars = (fit.initial_cost, fit.final_cost, fit.data_cost, fit.stability_cost, fit.prior_cost)
        assert all(isfinite(v) for v in fit.predictions)
        runs.append((tuple(pack(f"{len(values)}d", *values) for values in (*arrays, scalars)),
                     fit.statuses, fit.status, fit.termination, fit.iterations, fit.residual_evaluations,
                     fit.jacobian_evaluations, fit.trial_failures, fit.covariance.status))
    assert runs[0] == runs[1]


def test_pure_named_declarations_and_worker_transport(evidence: Any) -> None:
    parameters = Parameters.from_json(parameters_json("gross-2001-propane", 3), components=("propane",))
    model = Pure(parameters)
    declaration = critical("propane", 375, 1e6, 5000)
    critical_rows = [row(parameters, name, declaration, mass_basis=False) for name in CRITICAL_KINDS]
    expected = solve_equilibrium(model, declaration)
    assert expected.temperature is not None and expected.pressure is not None
    refs = (expected.temperature, expected.pressure, expected.molar_densities[0])
    assert pack("3d", *(available(model, item) for item in critical_rows)) == pack("3d", *refs)
    mass = row(parameters, "critical_density", declaration, mass_basis=True)
    assert available(model, mass) == pytest.approx(expected.molar_densities[0] * 0.044096, rel=1e-10)

    sat = saturation("propane", 290.0, Free(8e5))
    vaporization = row(parameters, "enthalpy_of_vaporization", sat, phase="V", denominator_phase="L")
    state = solve_equilibrium(model, sat)
    assert state.pressure is not None
    isobaric = replace(sat, T=Free(300.0), P=state.pressure)
    other = row(parameters, "enthalpy_of_vaporization", isobaric, phase="V", denominator_phase="L")
    assert available(model, other) == pytest.approx(available(model, vaporization), rel=1e-10)
    unseeded = row(parameters, "enthalpy_of_vaporization", replace(sat, P=Free()), phase="V", denominator_phase="L")
    assert available(model, unseeded) == pytest.approx(available(model, vaporization), rel=1e-10)
    with pytest.raises(ParameterError, match="critical declaration"):
        row(parameters, "critical_temperature", sat)
    with pytest.raises(ParameterError, match="requires vapor phase"):
        reg.predict(model, row(parameters, "enthalpy_of_vaporization", sat, phase="L", denominator_phase="V"))

    high_T = row(parameters, "enthalpy_of_vaporization", replace(sat, T=380.0), phase="V", denominator_phase="L")
    unavailable = reg.predict(model, high_T)
    assert unavailable.value is None and "no coexisting density roots" in unavailable.message
    binary = synthetic_parameters((ETHANE, ETHANE), pairs=[("k_ij", (0, 1), 0.0)])
    two_species = replace(sat, feed=Amounts({"s0": 0.5, "s1": 0.5}))
    with pytest.raises(ParameterError, match="single supported component"):
        reg.predict(Mixture(binary), row(binary, "enthalpy_of_vaporization", two_species, phase="V", denominator_phase="L"))
    coalesced = Problem(
        T=400.0, P=Free(5e6),
        phases=[Phase("L", kind="liquid", support=("s0",), packing_guess=0.05),
                Phase("V", kind="vapor", amount=Pinned(0), support=("s0",), packing_guess=0.05)],
        feed=Amounts({"s0": 1.0, "s1": 0.0}),
    )
    coalesced_refusal = reg.predict(Mixture(binary), row(binary, "enthalpy_of_vaporization", coalesced, phase="V", denominator_phase="L"))
    assert coalesced_refusal.status == STATUS.TopologyEvent and coalesced_refusal.value is None

    cv = reg.isochoric_heat_capacity(parameters, 290.0, 1e6, {"propane": 1.0}, phase="liquid",
                                    observed=0.0, form="difference", scale=1.0)
    for thermal, cause in ((None, "missing_record"), (record(p3_forms()["polynomial"], lower=300.0), "outside_interval")):
        refusal = reg.predict(Pure(parameters, thermochemistry=thermal), cv)
        assert refusal.status == STATUS.ThermochemistryUnavailable and cause in refusal.message
    thermal = record(p3_forms()["polynomial"])
    coordinate = reg.coordinate(parameters, [("dispersion_energy_over_k", "propane", 1.0)],
                                origin=208.11, scale=10.0, bounds=(188.11, 228.11))
    # Scale each physical row before fitting across quantities with different SI magnitudes.
    rows = [*critical_rows, vaporization, cv]
    for item, value in zip(rows, (*refs, available(model, vaporization), available(Pure(parameters, thermochemistry=thermal), cv)), strict=True):
        item.scale = abs(value)
    recovered(evidence, "propane", parameters, rows, coordinate, thermal)


def test_associating_critical_vaporization_and_heat_capacity_columns(evidence: Any) -> None:
    parameters = Parameters.from_json(parameters_json("ascani-2022-case-study-2-electrolyte-lle", 3), components=("water",))
    model = Pure(parameters)
    declaration = critical("water", 699.9801552748312, 38835718.7905412, 19538.888203752565)
    rows = [row(parameters, name, declaration, mass_basis=False) for name in CRITICAL_KINDS]
    sat = saturation("water", 400.0, Free(2.5e5))
    rows.append(row(parameters, "enthalpy_of_vaporization", sat, phase="V", denominator_phase="L"))
    thermal = record(p3_forms()["polynomial"], upper=450.0)
    cv = reg.isochoric_heat_capacity(parameters, 400.0, 1e6, {"water": 1.0}, phase="liquid",
                                    observed=0.0, form="difference", scale=1.0)
    fluid = Pure(parameters, thermochemistry=thermal)
    assert available(fluid, cv) == pytest.approx(fluid.state(400.0, P=1e6, phase="liquid").total_isochoric_heat_capacity, rel=1e-10)
    rows.append(cv)
    coordinates = [reg.coordinate(parameters, [(family, "water", 1.0)], origin=value, scale=step)
                   for family, value, step in (("dispersion_energy_over_k", 353.95, 10.0), ("segment_diameter", 2.7927, 0.1))]
    check_columns(evidence, "associating", parameters, rows, coordinates, thermal)
    assert available(model, rows[3]) > 0.0


def test_halite_decades_absent_solid_columns_and_recovery(evidence: Any) -> None:
    parameters = held_parameters()
    model = Mixture(parameters)
    excess = halite_in_water(7.5)
    name = excess.solids[0].name
    amount = row(parameters, "solid_amount", excess, phase=name)
    solved = solve_equilibrium(model, excess)
    assert solved.success and solved.solid_amounts[0] > 0
    ns = available(model, amount)
    assert pack("d", ns) == pack("d", solved.solid_amounts[0])
    absent = reg.predict(model, row(parameters, "solid_amount", halite_in_water(5.0), phase=name))
    assert absent.status == STATUS.TopologyEvent and absent.value is None and "absent" in absent.message
    with pytest.raises(ParameterError, match=r"requires a Pinned\(0\) solid"):
        reg.predict(model, row(parameters, "solid_saturation_index", excess, phase=name))

    liquid = Amounts(dict(zip(parameters.component_ids,
                              [solved.amounts[0] * x for x in solved.mole_fractions], strict=True)))
    K = exp(HALITE_LN_K)
    pinned = replace(excess.solids[0], amount=Pinned(0), correlation=None, equilibrium_constant=K)
    shifted = []
    for shift in (0.0, 0.5, -0.5):
        solid = replace(pinned, equilibrium_constant=K * 10 ** (-shift))
        index = row(parameters, "solid_saturation_index", replace(excess, feed=liquid, solids=[solid]), phase=name)
        prediction = reg.predict(model, index)
        assert prediction.status == STATUS.Available and prediction.unit == "decades"
        assert prediction.value == pytest.approx(shift, rel=1e-10, abs=1e-10 if shift == 0 else 1e-12)
        assert prediction.solved is not None
        assert pack("d", prediction.value) == pack("d", prediction.solved.solid_affinity_decades[0])
        evidence.observe(f"halite/shift-{shift}", value=prediction.value, amount=ns, expected=shift)
        shifted.append(index)
    saturated_fractions = dict(zip(parameters.component_ids, solved.mole_fractions, strict=True))
    thermal = record(*(p3_forms()["polynomial"] for _ in parameters.component_ids))
    assert isinstance(excess.P, float)
    cv = reg.isochoric_heat_capacity(parameters, HALITE_T, excess.P, saturated_fractions, phase="liquid",
                                    observed=0.0, form="difference", scale=40.0)
    fluid = Mixture(parameters, thermochemistry=thermal)
    state = fluid.state(HALITE_T, P=excess.P, x=saturated_fractions, phase="liquid")
    assert available(fluid, cv) == pytest.approx(state.total_isochoric_heat_capacity, rel=1e-10)
    coordinates = [
        reg.coordinate(parameters, [(family, target, 1.0)], origin=origin, scale=scale, bounds=(origin - 2 * scale, origin + 2 * scale))
        for (family, target, scale), (_, _, origin) in zip((
            ("dispersion_energy_over_k", "sodium-cation", 10.0),
            ("segment_diameter", "chloride-anion", 0.1),
            ("k_ij", ("chloride-anion", "water"), 0.1),
        ), HALITE_PARAMETERS, strict=True)
    ]
    rows = [amount, shifted[1], cv]
    check_columns(evidence, "halite", parameters, rows, coordinates, thermal)
    more_solid = row(parameters, "solid_amount", halite_in_water(8.5), phase=name)
    recovered(evidence, "solid-amount", parameters, [amount, more_solid], coordinates[0])
    recovered(evidence, "solid-index", parameters, shifted[1:], coordinates[0])

    uncertainty = reg.MeasurementUncertainty()
    measured_T = reg.measured_input(parameters, "temperature", sigma=1.0, bounds=(290, 310), unit="K")
    uncertainty.groups = [reg.measurement_group(parameters, [0], [measured_T])]
    uncertainty.output_sigma = [0.02]
    refused = reg.fit(parameters, coordinates[:1], shifted[1:2], uncertainty=uncertainty,
                      controls=reg.FitControls(maximum_iterations=50, maximum_elapsed_time_seconds=60))
    failure, = refused.failures
    assert refused.status == "initial_evaluation_failed" and failure.status == STATUS.ActionUnavailable
    assert "no admitted ln K temperature slope" in failure.message



def test_cell_potential_calibration(evidence: Any) -> None:
    water, proton, chloride = "water", "hydrogen-cation", "chloride-anion"
    parameters = Parameters.from_json(parameters_json("figiel-yu-held-2025", 4), components=(water, proton, chloride))
    model = Mixture(parameters)
    law_name = "HCl cell"
    gas_constant = _core.GAS_CONSTANT_J_PER_MOL_K
    faraday = 6.02214076e23 * 1.602176634e-19
    molality = 0.1
    truth = (6.0, 120.0, 1.2, 0.0)
    law = ReactionLogPolynomial(*truth, 300.0, 250.0, 450.0, "Harned")
    laws = {law_name: law}

    def declaration(T: float, salt: float = molality) -> Problem:
        return Problem(T=T, P=1e5, feed=Amounts({water: 1.0, proton: salt * parameters.molar_masses[0], chloride: salt * parameters.molar_masses[0]}),
                       phases=[Phase("L", kind="liquid", support=[water, proton, chloride])])

    def terms(problem: Problem) -> list[tuple[float, reg.Observation]]:
        return [(1.0, row(parameters, "solute_activity", problem, phase="L", species=[ion], solvent=water))
                for ion in (proton, chloride)]

    def cell(activity_terms: list[tuple[float, reg.Observation]], n: float = 1.0) -> reg.Observation:
        return reg.cell_potential(activity_terms, calibration_law=law_name, electron_count=n, observed=0, scale=1)

    # The packet supplies numerical test parameters. The three temperatures test the law rank.
    temperatures = (280.0, 320.0, 370.0)
    problems = [declaration(T) for T in temperatures]
    cells = [cell(terms(problem)) for problem in problems]
    for T, problem, item in zip(temperatures, problems, cells, strict=True):
        gamma = reg.electrolyte(parameters, "mean_ionic_activity_coefficient", T, 1e5, {water: 1.0},
                                ions=(proton, chloride), stoichiometry=(1, 1), molality=molality,
                                observed=1, form="difference", scale=1)
        mean = available(model, gamma)
        expected = gas_constant * T / faraday * (truth[0] + truth[1] / T + truth[2] * log(T / 300)
                                                 - 2 * log(molality * mean))
        prediction = reg.predict(model, item, calibration_laws=laws)
        assert prediction.status == STATUS.Available and prediction.value is not None, prediction.message
        assert prediction.unit == "V"
        evidence.compare(f"cell/identity/{T}", prediction.value, expected, difference=prediction.value - expected)
        assert prediction.value == pytest.approx(expected, rel=1e-10, abs=0)
        reference = solve_equilibrium(model, problem)
        assert prediction.solved is not None
        for actual, baseline in (
            (prediction.solved.mole_fractions, reference.mole_fractions),
            (prediction.solved.molar_densities, reference.molar_densities),
            (prediction.solved.amounts, reference.amounts),
        ):
            assert pack(f"{len(actual)}d", *actual) == pack(f"{len(baseline)}d", *baseline)

    coefficients = [
        reg.reaction_coordinate(law_name, letter, origin=value, scale=scale)
        for letter, value, scale in zip("abcd", truth, (1.0, 300.0, 1.0, 0.003), strict=True)
    ]
    # Exercise a solvent term and a different electron count in the same solved-state action batch.
    solvent = row(parameters, "solvent_activity", problems[0], phase="L", species=[water])
    solvent_cell = cell([*terms(problems[0]), (-0.5, solvent)], n=2.0)
    eos = reg.coordinate(parameters, [("dispersion_energy_over_k", water, 1.0)], origin=353.95, scale=20.0)
    check_columns(evidence, "cell/jacobian", parameters, [*cells, solvent_cell],
                  [eos, *coefficients], calibration_laws=laws)

    observed = _core.observations_at(parameters._native, coefficients[:3], [0.0] * 3, [], cells, [0.0] * 3,
                                     calibration_laws=laws)
    def controls(workers: int) -> reg.FitControls:
        return reg.FitControls(maximum_iterations=50, maximum_elapsed_time_seconds=60, workers=workers,
                               function_tolerance=1e-16, gradient_tolerance=1e-14, parameter_tolerance=1e-12)

    # Two readings of the same cell 30 mV apart. Each anchor changes the calibration intercept.
    readings = _core.observations_at(parameters._native, coefficients[:1], [0.0], [], [cells[0], cells[0]],
                                     [-0.01, 0.02], calibration_laws=laws)
    front = reg.pareto(parameters, coefficients[:1], readings, objectives=[[0], [1]], weights=[4.0, 9.0],
                       method=reg.EpsilonConstraint(0, [0.25]), controls=controls(1), calibration_laws=laws,
                       tolerance=1e-7, shared_iterations=100, shared_seconds=60)
    assert front.stop == "none"
    assert front.payoff[0] == pytest.approx([0.0, 0.00405], rel=1e-10, abs=1e-12)
    assert front.payoff[1] == pytest.approx([0.0018, 0.0], rel=1e-10, abs=1e-12)
    evidence.observe("cell/weighted-payoff", payoff=front.payoff)

    runs = []
    for workers in (1, 2):
        result, = reg.fit(parameters, coefficients[:3], observed, starts=[[0.2, -0.2, 0.2]], calibration_laws=laws,
                          controls=controls(workers), prediction_rows=[solvent_cell])
        assert result.usable and result.status == "converged", (result.status, result.message)
        assert result.covariance.rank == 3
        assert result.physical == pytest.approx(truth[:3], rel=1e-6, abs=0)
        fitted = result.chart.reaction_laws[law_name]
        assert (fitted.a, fitted.b, fitted.c) == tuple(result.physical)
        predicted = result.prediction_uncertainty[0]
        assert predicted.observation_status == STATUS.Available and predicted.value is not None
        relative_errors = [abs(a - b) / abs(b) for a, b in zip(result.physical, truth[:3], strict=True)]
        evidence.observe(f"cell/recovery/workers-{workers}", result=result.physical, relative_errors=relative_errors,
                         rank=result.covariance.rank, cost=result.final_cost)
        arrays = (result.physical, result.optimizer, result.predictions, result.residuals,
                  result.optimizer_jacobian, [predicted.value])
        runs.append((tuple(pack(f"{len(a)}d", *a) for a in arrays), result.statuses, result.status, result.termination))
    assert runs[0] == runs[1]
    evidence.observe("cell/worker-identity-and-state", worker_bit_identity=True, liquid_state_bit_identity=True)

    deficient, = reg.fit(parameters, coefficients, observed, starts=[[0.2, -0.2, 0.2, 0.1]],
                         calibration_laws=laws, controls=controls(1))
    assert deficient.usable and deficient.covariance.status == "rank_deficient" and deficient.covariance.rank == 3
    evidence.observe("cell/rank-deficiency", rank=deficient.covariance.rank, status=deficient.covariance.status)

    with pytest.raises(ParameterError, match="charge-neutral"):
        reg.predict(model, cell(terms(problems[0])[:1]), calibration_laws=laws)
    with pytest.raises(ParameterError, match="electron count"):
        reg.predict(model, cell(terms(problems[0]), n=0.0), calibration_laws=laws)
    with pytest.raises(ParameterError, match="named calibration law"):
        reg.predict(model, cells[0])
    with pytest.raises(ParameterError, match="cell activity is nonpositive"):
        reg.predict(model, cell(terms(declaration(280.0, 0.0))), calibration_laws=laws)

    collision = replace(problems[0], reactions=[Reaction({water: -1.0, proton: 1.0, chloride: 1.0},
                                                        name=law_name, equilibrium_constant=1.0)])
    conflicting_row = row(parameters, "phase_density", collision, phase="L", mass_basis=False)
    refused = reg.fit(parameters, coefficients[:3], [*observed, conflicting_row], calibration_laws=laws, controls=controls(1))
    assert refused.status == "invalid_setup" and "collides with an equilibrium reaction" in refused.message
    shift = reg.reaction_enthalpy_shift(law_name, pivot_temperature=300.0, origin=0, scale=1, bounds=(-1, 1))
    log_shift = reg.reaction_log_shift({law_name: 1.0, "other": -1.0}, origin=0, scale=1, bounds=(-1, 1))
    for coordinate in (shift, log_shift):
        refused = reg.fit(parameters, [coordinate], observed, calibration_laws=laws, controls=controls(1))
        assert refused.status == "invalid_setup" and "shift on a calibration law" in refused.message
    evidence.observe("cell/refusals", charged_terms=True, electron_count=True, missing_law=True,
                     nonpositive_activity=True, name_collision=True, enthalpy_shift=True, log_shift=True)


RESPONSES = (
    (reg.speed_of_sound, "speed_of_sound", "m/s"),
    (reg.isothermal_compressibility, "isothermal_compressibility", "1/Pa"),
    (reg.thermal_expansivity, "isobaric_expansivity", "1/K"),
    (reg.joule_thomson, "joule_thomson_coefficient", "K/Pa"),
)


@pytest.mark.parametrize("fixture", ["propane", "water", "brine"])
def test_pressure_response_columns_and_recovery(fixture: str, evidence: Any) -> None:
    if fixture == "brine":
        parameters = aqueous_electrolyte()
        x = {"s0": 0.96, "s1": 0.02, "s2": 0.02}
        directions = [("dispersion_energy_over_k", "s1", 230., 10.),
                      ("segment_diameter", "s2", 2.756, 0.1),
                      ("k_ij", ("s0", "s1"), -0.3, 0.1)]
    else:
        propane = fixture == "propane"
        packet = "gross-2001-propane" if propane else "ascani-2022-case-study-2-electrolyte-lle"
        parameters = Parameters.from_json(parameters_json(packet, 3), components=(fixture,))
        x = {fixture: 1.}
        directions = [("dispersion_energy_over_k", fixture, 208.11 if propane else 353.95, 10.),
                      ("segment_diameter", fixture, 3.6184 if propane else 2.7927, 0.1)]
    coordinates = [reg.coordinate(parameters, [(family, target, 1.)], origin=origin, scale=scale,
                                  bounds=(origin - 2 * scale, origin + 2 * scale))
                   for family, target, origin, scale in directions]
    if fixture == "water":
        coordinates.extend(reg.coordinate(parameters, [(family, parameters.site_ids, 1.)], origin=value, scale=step)
                           for family, value, step in (("association_energy_over_k", 2425.7, 100.), ("association_volume", 0.04509, 0.005)))
    thermal = record(*(p3_forms()["polynomial"] for _ in x))
    model = (Mixture if fixture == "brine" else Pure)(parameters, thermochemistry=thermal)
    rows = []
    label = f"response/{fixture}"
    points = [(290., 1e6, "liquid"), (330., 5e5, "vapor")] if fixture == "propane" else [(298.15, 1e5, "liquid")]
    for T, P, phase in points:
        state = model.state(T, P=P, x=x, phase=phase, derived_properties=True)
        for declare, name, unit in RESPONSES:
            expected = getattr(state, name)
            assert expected is not None and expected != 0.
            item = declare(parameters, T, P, x, phase=phase, observed=0., form="difference", scale=abs(expected))
            prediction = reg.predict(model, item)
            evidence.compare(f"{label}/{phase}/{name}", prediction.value, expected, unit=prediction.unit)
            assert prediction.status == STATUS.Available and prediction.unit == unit
            assert prediction.value == pytest.approx(expected, rel=1e-10, abs=0.)
            assert prediction.residual == pytest.approx(1. if expected > 0 else -1., rel=1e-10)
            rows.append(item)
    check_columns(evidence, label, parameters, rows, coordinates, thermal)
    if fixture == "propane":
        for i, (_, name, _) in enumerate(RESPONSES):
            recovered(evidence, f"{label}/{name}", parameters, rows[i::len(RESPONSES)], coordinates[0], thermal)


def test_pressure_response_independent_availability(evidence: Any) -> None:
    parameters = synthetic_parameters([ETHANE])
    rows = [declare(parameters, 290., 1e6, {"s0": 1.}, phase="vapor", observed=0., form="difference", scale=1.)
            for declare, _, _ in RESPONSES]
    coordinate = reg.coordinate(parameters, [("segment_diameter", "s0", 1.)], origin=ETHANE[2], scale=0.1)
    for thermal, cause in ((None, "missing_record"), (record(p3_forms()["polynomial"], lower=300.), "outside_interval")):
        model = Pure(parameters, thermochemistry=thermal)
        for item in (rows[0], rows[3]):
            prediction = reg.predict(model, item)
            assert prediction.status == STATUS.ThermochemistryUnavailable and cause in prediction.message
        check_columns(evidence, f"response/{cause}", parameters, rows[1:3], [coordinate], thermal)


@pytest.mark.parametrize("associated", [False, True])
def test_virial_columns_and_recovery(associated: bool, evidence: Any) -> None:
    if associated:
        parameters = synthetic_parameters([ETHANE], [("association_energy_over_k", (0, 1), 1804.17),
                                                      ("association_volume", (0, 1), 0.2039)], ([0, 0], [1, 1]))
    else:
        parameters = synthetic_parameters([ETHANE])
    model = Pure(parameters)
    coordinates = [reg.coordinate(parameters, [(family, "s0", 1.0)], origin=value, scale=step, bounds=(0.8 * value, 1.2 * value))
                   for family, value, step in zip(("segment_count", "segment_diameter", "dispersion_energy_over_k"),
                                                  ETHANE[1:], (0.1, 0.1, 10.), strict=True)]
    if associated:
        coordinates.extend(reg.coordinate(parameters, [(family, parameters.site_ids, 1.0)], origin=value, scale=step)
                           for family, value, step in (("association_energy_over_k", 1804.17, 100.), ("association_volume", 0.2039, 0.01)))
    rows = []
    for temperature in (300., 350., 400.):
        owner = model.virial_coefficients(temperature)
        for declare, value, unit in ((reg.second_virial, owner.second, "m^3/mol"), (reg.third_virial, owner.third, "m^6/mol^2")):
            item = declare(parameters, temperature, {"s0": 1.}, observed=value, form="difference", scale=abs(value))
            prediction = reg.predict(model, item)
            assert prediction.unit == unit and prediction.value == value and prediction.residual == 0.
            assert prediction.branch is None and prediction.solved is None
            rows.append(item)
    label = "virial/associated" if associated else "virial/pure"
    check_columns(evidence, label, parameters, rows, coordinates)
    for index, kind in enumerate(("B", "C")):
        recovered(evidence, f"{label}/{kind}", parameters, rows[index::2], coordinates[1])


def test_virial_ties_and_reaction_columns(evidence: Any) -> None:
    parameters = synthetic_parameters([ETHANE, ETHANE], [("k_ij", (0, 1), 0.03)])
    coordinates = [
        reg.coordinate(parameters, [("segment_diameter", "s0", 1.), ("segment_diameter", "s1", 1.1)], origin=ETHANE[2], scale=0.1),
        reg.reaction_coordinate("cal", "a", origin=1., scale=1.),
        reg.coordinate(parameters, [("k_ij", ("s0", "s1"), 1.)], origin=0.03, scale=0.01),
    ]
    laws = {"cal": reg.ReactionLogPolynomial(1., 0., 0., 0., 300., 250., 450., "calibration")}
    rows = [declare(parameters, 300., {"s1": 1 - x, "s0": x}, observed=0., form="difference", scale=1.)
            for x in (0.25, 0.75) for declare in (reg.third_virial, reg.second_virial)]
    check_columns(evidence, "virial/tied", parameters, rows, coordinates, calibration_laws=laws)
    result = reg.differentiate(parameters, coordinates, rows, optimizer=[0.] * 3, calibration_laws=laws)
    assert result.gradient[3::4] == result.optimizer_gradient[1::3] == [0.] * len(rows)
    assert result.predictions[0] != result.predictions[2]


def test_virial_admission_and_individual_refusals() -> None:
    parameters = synthetic_parameters([(16.04, 1., 3.7039, 0.), ETHANE], [("k_ij", (0, 1), 0.)])
    model = Mixture(parameters, active_parameters=[reg.active_parameter(parameters, "dispersion_energy_over_k", "s0"),
                                                   reg.active_parameter(parameters, "segment_diameter", "s1")])
    x = {"s1": 0.5, "s0": 0.5}
    owner = model.virial_coefficients(300., x, parameter_columns=True)
    for declare, name in ((reg.second_virial, "second"), (reg.third_virial, "third")):
        item = declare(parameters, 300., x, observed=0., form="difference", scale=1.)
        gradient = reg.differentiate(model, item)
        assert gradient.central_value == getattr(owner, name) == available(model, item)
        assert gradient.status == STATUS.ActionUnavailable and "column 0: UnlikeEnergyRoot" in gradient.message
        assert gradient.virial_columns[0].status == _core.VirialParameterStatus.UnlikeEnergyRoot
        assert gradient.value[1] == getattr(owner.parameter_columns[1], name)
        for temperature, fractions in ((0., x), (float("inf"), x), (300., {"s0": 0.2}),
                                       (300., {"s0": -0.1, "s1": 1.1}), (300., {"s0": float("nan")})):
            with pytest.raises(ParameterError):
                reg.predict(model, declare(parameters, temperature, fractions, observed=0., form="difference", scale=1.))
        charged = held_parameters()
        with pytest.raises(ParameterError, match="neutral model"):
            reg.predict(Mixture(charged), declare(charged, 300., {"water": 1.}, observed=0., form="difference", scale=1.))
    coordinates = [reg.coordinate(parameters, [(family, name, 1.)], origin=value, scale=1.)
                   for family, name, value in (("dispersion_energy_over_k", "s0", 0.), ("segment_diameter", "s1", ETHANE[2]))]
    rows = [declare(parameters, 300., x, observed=0., form="difference", scale=1.) for declare in (reg.second_virial, reg.third_virial)]
    failed = reg.fit(parameters, coordinates, rows, controls=reg.FitControls(maximum_iterations=10, maximum_elapsed_time_seconds=60))
    failure = failed.failures[0]
    assert failure.status == STATUS.ActionUnavailable and failure.central_value == owner.second
    assert failure.virial_columns[0].status == _core.VirialParameterStatus.UnlikeEnergyRoot
    assert failure.virial_columns[1].second == owner.parameter_columns[1].second
    face = {"s1": 1.}
    log_row = reg.second_virial(parameters, 300., face, observed=1., form="log_ratio")
    prediction = reg.predict(model, log_row)
    assert prediction.status == STATUS.NonpositiveLogArgument and prediction.value is not None and prediction.value < 0.
    log_row.observed = -1.
    with pytest.raises(ParameterError, match="positive LogRatio"):
        reg.predict(model, log_row)
    positive = model.virial_coefficients(300., face).third
    assert positive > 0.
    log_c = reg.third_virial(parameters, 300., face, observed=positive, form="log_ratio")
    assert reg.predict(model, log_c).residual == 0.
    assert reg.differentiate(model, log_c).value[0] == 0.


def test_reference_rows_by_name() -> None:
    parameters = synthetic_parameters([(16.04, 1., 3.7039, 150.03), ETHANE], [("k_ij", (0, 1), 0.)])
    model = Mixture(parameters, solver_options={"EQUILIBRIUM_ROW_RESIDUAL": 1e-7})
    x = {"s1": 0.5, "s0": 0.5}
    phases = dict.fromkeys(x, "liquid")
    rows = [
        declare(parameters, 140., 2e6, x, phase="liquid", pure_phases=phases, observed=0., form="difference", scale=1.)
        for declare in (reg.excess_enthalpy, reg.excess_volume)
    ]
    rows.extend(declare(parameters, 140., 2e6, {"s0": 1.}, phase="liquid", solute="s1", observed=0., form="difference", scale=1.)
                for declare in (reg.infinite_dilution_activity_coefficient, reg.henry_constant))
    predictions = [reg.predict(model, item) for item in rows]
    assert [p.unit for p in predictions] == ["J/mol", "m^3/mol", "1", "Pa"]
    assert [entry["value"] for p in predictions for entry in p.solver_options
            if entry["name"] == "EQUILIBRIUM_ROW_RESIDUAL"] == [1e-7] * len(rows)
    assert all(p.status == STATUS.Available for p in predictions)
    mixing, insertion = predictions[0].mixing, predictions[-1].insertion
    assert mixing is not None and insertion is not None
    assert [p.value for p in predictions] == [v.value for v in mixing.results] + [insertion.log_gamma_infinity, insertion.henry_constant_px]
    coordinates = [
        reg.coordinate(parameters, [("segment_diameter", "s0", 1.), ("segment_diameter", "s1", ETHANE[2] / 3.7039)], origin=3.7039, scale=0.1),
        reg.reaction_coordinate("cal", "a", origin=1., scale=1.),
    ]
    laws = {"cal": reg.ReactionLogPolynomial(1., 0., 0., 0., 140., 130., 160., "calibration")}
    result = reg.differentiate(parameters, coordinates, rows, optimizer=[0., 0.], calibration_laws=laws)
    assert result.gradient[2::3] == result.optimizer_gradient[1::2] == [0.] * len(rows)
    assert all(isfinite(v) and v != 0. for v in result.optimizer_gradient[::2])
    rows[0].pure_branches = [_core.DensityBranch.Liquid, _core.DensityBranch.Unspecified]
    with pytest.raises(ValueError, match="pure branch"):
        reg.predict(model, rows[0])
    rows[-1].branch = _core.DensityBranch.Vapor
    with pytest.raises(ValueError, match="liquid background"):
        reg.predict(model, rows[-1])
    rows[-2].species = [0]
    with pytest.raises(ValueError, match="absent solute"):
        reg.predict(model, rows[-2])
