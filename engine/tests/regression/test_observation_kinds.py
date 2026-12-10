"""Public declarations and numerical falsifiers for regression observation kinds."""
from dataclasses import replace
from math import exp, isfinite
from struct import pack
from sys import float_info
from typing import Any

import pytest

from epcsaft import Mixture, ParameterError, Parameters, Pure, _core
from epcsaft import regression as reg
from epcsaft.equilibrium import Amounts, CriticalDeclaration, Free, Phase, Pinned, Problem, solve_equilibrium
from tests.native_inputs import ETHANE, HALITE_LN_K, HALITE_T, halite_in_water, held_parameters, p3_forms, parameters as synthetic_parameters, record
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
                  coordinates: list[reg.Coordinate], thermal: Any = None) -> None:
    size = len(coordinates)

    def point(k: int, h: float) -> reg.ObservationEvaluation:
        optimizer = [0.0] * size
        optimizer[k] = h
        result = reg.differentiate(parameters, coordinates, rows, optimizer=optimizer, thermochemistry=thermal)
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
                             difference=difference, limit=tolerance)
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
        for family, target, origin, scale in (
            ("dispersion_energy_over_k", "sodium-cation", 230.0, 10.0),
            ("segment_diameter", "chloride-anion", 2.756, 0.1),
            ("k_ij", ("chloride-anion", "water"), -0.25, 0.1),
        )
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
