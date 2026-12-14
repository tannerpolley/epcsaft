"""Independent basis, fit and joint-information checks for the dense chart."""

import json
import math
from typing import Any

import pytest

from epcsaft import Mixture, Parameters, regression as reg
from epcsaft.equilibrium import Amounts, Phase, Problem
from tests.native_inputs import aqueous_electrolyte, budget, p3_forms, record
from tests.packets import parameters_json
from tests.regression.test_fit import coordinates, neutral_binary
from tests.regression.test_loss_prior import constant_rows
from tests.regression.test_temperature_laws import _document, _law

IDENTITIES = [f"manufactured/k01/{name}" for name in ("a0", "a1", "a2", "a3", "s")]
CENTER, HALF, REFERENCE = 323.15, 50.0, 298.15


def law_chart(p: Parameters, terms: tuple[int, ...]) -> reg.CoordinateSet:
    block = reg.chebyshev_reciprocal_map(p, IDENTITIES, center=CENTER, half_width=HALF, reference=REFERENCE, terms=terms)
    return reg.CoordinateSet([reg.coordinate(p, [], origin=0, scale=1) for _ in terms], block)


def test_chebyshev_reciprocal_export_and_recovery() -> None:
    doc: dict[str, Any] = _document()
    doc["pairs"][0]["coefficients"][0]["temperature_law"]["reference_temperature"] = {"magnitude": REFERENCE, "unit": "kelvin"}
    p = Parameters.from_mapping(doc)
    chart = law_chart(p, (0, 1, 2, 3, 4))
    u = [-0.25, 0.02, 0.01, -0.003, 0.19]
    mapped = reg.evaluate_coordinates(p, chart, u, [])
    assert chart.start(mapped.parameters) == pytest.approx(u, abs=1e-10, rel=0)
    a, b, c, d, s = mapped.physical
    for temperature in (273.15, REFERENCE, CENTER, 348.15, 373.15):
        x, z = (temperature - CENTER) / HALF, temperature - REFERENCE
        h = CENTER / temperature
        # Independently differentiate the unexpanded basis, including x^4/T.
        k = u[0] + u[1]*x + u[2]*(2*x*x - 1) + u[3]*(4*x**3 - 3*x) + u[4]*x**4*h
        kt = (u[1] + 4*u[2]*x + u[3]*(12*x*x - 3) + 4*u[4]*x**3*h)/HALF - u[4]*x**4*h/temperature
        ktt = ((4*u[2] + 24*u[3]*x + 12*u[4]*x*x*h)/HALF**2
               + u[4]*h*(2*x**4/temperature**2 - 8*x**3/(temperature*HALF)))
        assert (a + z*(b + z*(c + z*d)) + s*(1/temperature - 1/REFERENCE),
                b + z*(2*c + 3*d*z) - s/temperature**2,
                2*c + 6*d*z + 2*s/temperature**3) == pytest.approx((k, kt, ktt), abs=1e-10, rel=0)
    subset = law_chart(p, (4, 0, 2))
    point = reg.evaluate_coordinates(p, subset, [u[4], u[0], u[2]], [])
    assert point.physical == pytest.approx(chart.physical([u[0], 0, u[2], 0, u[4]]), abs=1e-10, rel=0)
    assert subset.start(point.parameters) == pytest.approx([u[4], u[0], u[2]], abs=1e-10, rel=0)
    # A small cubic inconsistency must remain visible beside a 10^5 K slope.
    cubic = reg.coordinate(p, [("temperature_law_coefficient", IDENTITIES[3], 1)], origin=point.physical[3], scale=1e-10)
    broken = reg.evaluate_coordinates(Parameters(point.parameters, p.component_ids, p.site_ids), [cubic], [1], [])
    with pytest.raises(ValueError, match="not representable"):
        subset.start(broken.parameters)


def test_dense_validation_and_mirrored_targets() -> None:
    p = neutral_binary()
    sparse = coordinates(p)
    targets = [c.targets[0] for c in sparse]
    axes = [reg.coordinate(p, [], origin=o, scale=s, bounds=(-2, 2)) for o, s in ((1, 2), (0, 0.5))]
    block = reg.DenseAffineBlock(targets, [150.03, 0], [1e4, 0, 0, 1e-14])
    chart = reg.CoordinateSet(axes, block)
    # The unscaled matrix appears singular, while each row independently determines one base value.
    assert chart.start(p._native) == [-0.5, 0]
    with pytest.raises(ValueError, match="bounds"):
        reg.evaluate_coordinates(p, chart, [1, 0], [])
    with pytest.raises(ValueError, match="duplicate"):
        reg.CoordinateSet([sparse[0], *axes], block).start(p._native)
    for matrix, message in (([1, 2, 2, 4], "rank"), ([1, 2], "dimensions"), ([1, 0, 1, math.inf], "coefficient")):
        with pytest.raises(ValueError, match=message):
            reg.CoordinateSet(axes, reg.DenseAffineBlock(targets, [0, 0], matrix)).start(p._native)
    mixed = reg.CoordinateSet([axes[0], sparse[0]], reg.DenseAffineBlock([targets[1]], [0.01], [0.02]))
    out = reg.evaluate_coordinates(p, mixed, [0, 0], [])
    assert out.physical == pytest.approx([150, 0.03])
    assert out.map == [0, 10, 0.04, 0]
    assert reg.CoordinateSet(sparse).start(out.parameters) == pytest.approx([0, 0.3])  # reads both mirrored slots


def test_dense_covariance_and_prediction_are_chart_invariant() -> None:
    p = neutral_binary(152, -0.02)
    x = {"s0": 0.5, "s1": 0.5}
    model = Mixture(p)
    rows = [reg.density(p, t, model.state(t, rho=rho, x=x).pressure, x, phase="vapor",
                        observed=rho, form="difference", scale=1, mass_basis=False)
            for t, rho in ((210, 120), (260, 180), (320, 240), (285, 150))]
    uncertainty = reg.measurement_uncertainty(rows[:3], output_sigma=[0.01, 0.02, 0.03])
    sparse = coordinates(p)
    chart = reg.CoordinateSet([reg.coordinate(p, [], origin=0, scale=s) for s in (2, 0.5)],
                              reg.DenseAffineBlock([c.targets[0] for c in sparse], [152, -0.02], [2, 1, 0.01, -0.02]))
    legacy, dense = (reg.fit(p, cs, rows[:3], controls=budget(), uncertainty=uncertainty,
                             prediction_rows=rows[3:]) for cs in (sparse, chart))
    assert legacy.covariance.status == dense.covariance.status == "available"
    assert dense.chart.map == [4, 0.5, 0.02, -0.01]
    assert dense.covariance.physical == pytest.approx(legacy.covariance.physical, rel=1e-10)
    assert dense.covariance.base == pytest.approx([v*s for v, s in zip(dense.covariance.optimizer, (4, 1, 1, 0.25), strict=True)])
    variance = legacy.prediction_uncertainty[0].variance
    assert variance is not None and variance > 0
    assert dense.prediction_uncertainty[0].variance == pytest.approx(variance, rel=1e-10)
    scan = reg.profile_likelihood(p, chart, rows[:3], controls=budget(), uncertainty=uncertainty,
                                  base=dense, coordinate=0, grid=[0.01], thresholds=[1], noise_scale="known", seconds=30)
    point, = scan.points
    assert point.usable and point.optimizer[0] == 0.005
    assert point.physical == pytest.approx(chart.physical(point.optimizer))

    # The rectangular chart has two physical rows but only one optimizer column.
    line = reg.CoordinateSet([reg.coordinate(p, [], origin=0, scale=2)],
                             reg.DenseAffineBlock([c.targets[0] for c in sparse], [152, -0.02], [2, 0.01]))
    base = reg.fit(p, line, rows, controls=budget())
    draws = reg.fit(p, line, rows, controls=budget(), groups=[0, 1, 2, 3],
                    bootstrap=(base, [[2, 1, 0, 1]], [0.5]))
    assert len(base.physical_jacobian) == 8 and len(base.optimizer_jacobian) == 4
    assert draws.missing == 0 and len(draws.physical) == 2
    assert draws.records[0].starts[0].physical == pytest.approx([152, -0.02], rel=1e-10)


def test_conditional_information_spectra_and_tangents() -> None:
    # Orthogonal physical columns e1 and 2 e2, duplicated nuisance e3.
    data = [2, 0, 0, 0, 0, 6, 0, 0, 0, 0, 4, 5]
    result = reg.project_information(data, [2, 3, 4, 5], [1, 0], [2, 3], [3, 4], active_bounds=[0, 3])
    assert result.data.nuisance_rank == 1 and result.data.rank == 2
    assert result.data.singular_values == pytest.approx([6, 4])
    assert result.data.information == pytest.approx([36, 0, 0, 16])
    assert result.tangent.interest == [1] and result.tangent.nuisance == [2] and result.tangent.scales == [3]
    assert result.tangent.information == pytest.approx([36])
    assert result.augmented is None
    # Projection leaves only roundoff, and removing the active nuisance restores the direction.
    result = reg.project_information([1, 1, 2, 2, 3, 3], [1, 1], [0], [1], [2], active_bounds=[1], prior_jacobian=[1, 0])
    assert result.data.rank == 0 and result.data.singular_values[0] <= result.data.rank_floor
    assert result.tangent.nuisance == [] and result.tangent.information == pytest.approx([56])
    assert result.augmented is not None and result.augmented.rank == 1
    assert result.augmented.information == pytest.approx([4])
    wide = reg.project_information([3, 4], [1, 1], [0, 1], [], [1, 1]).data
    assert wide.rank == 1 and wide.singular_values == pytest.approx([5])
    _, v0, _, v1 = wide.right_vectors
    assert 3*v0 + 4*v1 == pytest.approx(0, abs=1e-14)
    assert v0*v0 + v1*v1 == pytest.approx(1)
    assert reg.project_information([], [1], [0], [], [1]).data.status == "empty_data"
    for values, scales in (([math.nan], [1]), ([1], [0]), ([1], [])):
        with pytest.raises(ValueError):
            reg.project_information(values, [1], [0], [], scales)


def test_prior_and_active_bound_in_fitted_information() -> None:
    p, coordinate, rows = constant_rows([2, 3])
    coordinate.scale, coordinate.upper = 0.5, 1
    result = reg.fit(p, [coordinate], rows, controls=budget(), priors=[reg.GaussianPrior([0], [1], [0.25])])
    assert result.covariance.active_bounds == [0]
    info = reg.conditional_information(result, [0], [], [3])
    assert info.data.information == pytest.approx([18])
    assert info.augmented is not None and info.augmented.information == pytest.approx([54])
    assert info.tangent.status == "no_free_interest"


def test_dense_thermal_observables() -> None:
    # A manufactured law on the three-component water/salt fixture.
    doc = json.loads(parameters_json("figiel-2025-reference-electrolytes", 4).read_text())
    water, na, cl = "water", "sodium-cation", "chloride-anion"
    # The activity packet omits the ionic molar masses needed by mass density.
    masses = dict(zip((water, na, cl), aqueous_electrolyte().molar_masses, strict=True))
    for component in doc["components"]:
        name = component["component_id"]
        if name in (na, cl):
            component["fixed"]["molar_mass"] = {"value": {"magnitude": masses[name], "unit": "kilogram / mole"}}
    pair = next(a for a in doc["pairs"] if {a["component_id_a"], a["component_id_b"]} == {water, na})
    law: dict[str, Any] = _law("k01")
    law["temperature_law"]["reference_temperature"] = {"magnitude": REFERENCE, "unit": "kelvin"}
    pair["coefficients"] = [{"family": "k_ij", **law}]
    p = Parameters.from_mapping(doc, components=(water, na, cl))
    chart = law_chart(p, (0, 1, 2, 3, 4))
    point = [-0.3, 0.02, 0.005, 0.001, 0.0002]
    thermal = record(*([p3_forms()["polynomial"]] * 3))
    temperature, pressure = 348.15, 1e5
    mi, mf, mw = 2.0, 1.0, p.molar_masses[0]
    added = (1/mf - 1/mi)/mw
    feeds = [{water: 1/(m*mw), na: 1.0, cl: 1.0} for m in (mi, mf)]
    start, end = (Problem(phases=[Phase("L", kind="liquid")], T=temperature, P=pressure, feed=Amounts(feed)) for feed in feeds)
    x = {key: n/sum(feeds[1].values()) for key, n in feeds[1].items()}
    rows = [
        reg.electrolyte(p, "mean_ionic_activity_coefficient", temperature, pressure, {water: 1}, ions=(na, cl),
                        stoichiometry=(1, 1), molality=mf, observed=1, form="difference", scale=1),
        reg.addition_enthalpy(p, start, end, {water: 1}, added, temperature, pressure, phase="liquid",
                              observed=0, form="difference", scale=1),
        reg.density(p, temperature, pressure, x, phase="liquid", observed=1000, form="difference", scale=1, mass_basis=True),
        reg.isobaric_heat_capacity(p, temperature, pressure, x, phase="liquid", observed=75, form="difference", scale=1),
    ]
    exact = reg.differentiate(p, chart, rows, optimizer=point, thermochemistry=thermal)

    def model_at(v: list[float]) -> Mixture:
        mapped = reg.evaluate_coordinates(p, chart, v, [])
        return Mixture(Parameters(mapped.parameters, p.component_ids, p.site_ids), thermochemistry=thermal)

    model = model_at(point)

    # Read enthalpies at the solved endpoint densities. A separate pressure
    # closure can shift the ~3 MJ endpoint by more than the heat-difference tolerance.
    chord = reg.predict(model, rows[1])
    assert chord.solved is not None and chord.final_solved is not None

    def extensive(feed: dict[str, float], rho: float) -> float:
        total = sum(feed.values())
        h = model.state(temperature, rho=rho, x={k: n/total for k, n in feed.items()}).total_enthalpy
        assert h is not None
        return total*h

    h_feed = model.state(temperature, P=pressure, x={water: 1}, phase="liquid").total_enthalpy
    assert h_feed is not None
    reference = (extensive(feeds[1], chord.final_solved.molar_densities[0])
                 - extensive(feeds[0], chord.solved.molar_densities[0]) - added*h_feed)/added
    assert exact.predictions[1] == pytest.approx(reference, rel=1e-10, abs=1e-10)
    for j in range(len(point)):
        # Two step sizes (1e-4 and 1e-5) agreed to 1.1e-7 relatively across
        # the 20 columns, with the largest cancellation in the extensive chord.
        step = 1e-4
        high, low = point.copy(), point.copy()
        high[j] += step
        low[j] -= step
        plus, minus = model_at(high), model_at(low)
        for i, row in enumerate(rows):
            yp, ym = reg.predict(plus, row).value, reg.predict(minus, row).value
            assert yp is not None and ym is not None
            fd = (yp - ym)/(2*step)
            assert exact.optimizer_gradient[i*len(point) + j] == pytest.approx(fd, rel=1e-6, abs=0), (i, j)


def test_dense_start_rejects_bound_violation_under_unrelated_rescaling() -> None:
    p = neutral_binary()
    sparse = coordinates(p)
    targets = [c.targets[0] for c in sparse[:2]]
    stored = reg.evaluate_coordinates(p, sparse[:2], [0.0, 0.0], [])
    k_shift = reg.coordinate(p, [("k_ij", (p.component_ids[0], p.component_ids[1]), 1)], origin=0.001, scale=1.0)
    shifted = reg.evaluate_coordinates(Parameters(stored.parameters, p.component_ids, p.site_ids), [k_shift], [0.0], [])
    params = Parameters(shifted.parameters, p.component_ids, p.site_ids)
    # Two equivalent charts with identical MD = diag(150, 1); the second rescales an unrelated coordinate by 1e-12.
    unscaled = reg.CoordinateSet(
        [reg.coordinate(params, [], origin=0.0, scale=1.0, bounds=(-1.0, 0.0)),
         reg.coordinate(params, [], origin=0.0, scale=1.0)],
        reg.DenseAffineBlock(targets, [0.0, 0.0], [150.0, 0.0, 0.0, 1.0]),
    )
    rescaled = reg.CoordinateSet(
        [reg.coordinate(params, [], origin=0.0, scale=1.0, bounds=(-1.0, 0.0)),
         reg.coordinate(params, [], origin=0.0, scale=1e12)],
        reg.DenseAffineBlock(targets, [0.0, 0.0], [150.0, 0.0, 0.0, 1e-12]),
    )
    for chart in (unscaled, rescaled):
        with pytest.raises(ValueError, match="not representable"):
            chart.start(params._native)


def test_chebyshev_reciprocal_map_validates_law_metadata() -> None:
    doc: dict[str, Any] = _document()  # fixture reference_temperature is 300 K
    p = Parameters.from_mapping(doc)
    with pytest.raises(ValueError, match="reference temperature mismatch"):
        reg.chebyshev_reciprocal_map(p, IDENTITIES, center=CENTER, half_width=HALF, reference=REFERENCE, terms=(0, 1))
    swapped = [IDENTITIES[1], IDENTITIES[0], IDENTITIES[2], IDENTITIES[3], IDENTITIES[4]]
    with pytest.raises(ValueError, match="coefficient roles"):
        reg.chebyshev_reciprocal_map(p, swapped, center=CENTER, half_width=HALF, reference=300.0, terms=(0, 1))
    # Cubic start recovery from a quadratic endpoint (stored a3 == 0) must accept QR roundoff.
    doc["pairs"][0]["coefficients"][0]["temperature_law"]["reference_temperature"] = {"magnitude": REFERENCE, "unit": "kelvin"}
    p_ref = Parameters.from_mapping(doc)
    quad = law_chart(p_ref, (0, 1, 2))
    cubic_chart = law_chart(p_ref, (0, 1, 2, 3))
    q_pt = reg.evaluate_coordinates(p_ref, quad, [-0.16, -0.24, 0.032], [])
    assert cubic_chart.start(q_pt.parameters) == pytest.approx([-0.16, -0.24, 0.032, 0.0], abs=1e-12, rel=0)
