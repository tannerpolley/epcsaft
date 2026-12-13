import math
from collections.abc import Callable, Sequence
from typing import Any, cast

import pytest

from epcsaft import (
    DensityActionDirection,
    DomainWarning,
    Mixture,
    ParameterError,
    Parameters,
    PressureActionDirection,
    PropertyActionStatus,
    PropertyObservable,
    Pure,
    trace,
)
from tests.native_inputs import mixed_difference, packet_metadata
from tests.packets import PACKETS, parameters_json


def test_public_residual_actions_match_independent_stencils(evidence: Any) -> None:
    path = parameters_json("gross-2001-methane-ethane", 3)
    components = ("methane", "ethane")
    model = Mixture(Parameters.from_json(path, components=components))
    temperature = 300.0
    density = 5000.0
    composition = (0.4, 0.6)
    central = model.state(temperature, rho=density, x=composition)
    observable = PropertyObservable.ResidualEnthalpy
    raw_density_directions = (
        (1.0, 0.0, (0.0, 0.0)),
        (0.0, 20.0, (0.0, 0.0)),
        (0.0, 0.0, (0.02, -0.02)),
    )
    raw_pressure_directions = (
        (1.0, 0.0, (0.0, 0.0)),
        (0.0, 1000.0, (0.0, 0.0)),
        (0.0, 0.0, (0.02, -0.02)),
    )
    density_directions = tuple(DensityActionDirection(*item) for item in raw_density_directions)
    pressure_directions = tuple(PressureActionDirection(*item) for item in raw_pressure_directions)
    metadata = packet_metadata(path, components)

    for chart, coordinate, raw, directions in (
        ("density", density, raw_density_directions, density_directions),
        ("pressure", central.pressure, raw_pressure_directions, pressure_directions),
    ):
        for order in range(1, 4):
            evaluate: Callable[[float, float, tuple[float, ...]], float]
            if chart == "density":
                result = model.density_actions(
                    temperature, density, x=composition,
                    observables=(observable,),
                    directions=cast(
                        Sequence[DensityActionDirection], directions[:order]
                    ),
                ).results[0]

                def evaluate_density(
                    t: float, rho: float, x: tuple[float, ...]
                ) -> float:
                    return model.state(t, rho=rho, x=x).residual_enthalpy

                evaluate = evaluate_density
            else:
                result = model.pressure_actions(
                    temperature, central.pressure, x=composition, phase="vapor",
                    anchor=central, observables=(observable,),
                    directions=cast(
                        Sequence[PressureActionDirection], directions[:order]
                    ),
                ).results[0]

                def evaluate_pressure(
                    t: float, pressure: float, x: tuple[float, ...]
                ) -> float:
                    return model.state(
                        t, P=pressure, x=x, phase="vapor", anchor=central,
                    ).residual_enthalpy

                evaluate = evaluate_pressure

            assert result.status == PropertyActionStatus.Available
            assert result.value is not None and result.action is not None
            assert math.isclose(result.value, central.residual_enthalpy, rel_tol=1e-12)
            steps = (0.2, 0.1) if chart == "density" else (0.1, 0.05)
            for step in steps:
                reference = mixed_difference(
                    evaluate, temperature, coordinate, composition, raw[:order], step,
                )
                evidence.compare(
                    f"public_actions/{chart}/order_{order}/step_{step}", model=result.action,
                    reference=reference, unit="J/mol",
                    inputs={
                        "T_K": temperature, "chart_coordinate": coordinate,
                        "composition": list(composition), "directions": raw[:order],
                        "dimensionless_step": step, "_parameters": metadata,
                    },
                )
                assert math.isclose(result.action, reference, rel_tol=2e-5, abs_tol=2e-8)


def test_public_action_availability_and_pure_identity() -> None:
    path = parameters_json("gross-2001-methane-ethane", 3)
    observable = PropertyObservable.ResidualEnthalpy
    mixture = Mixture(Parameters.from_json(path, components=("methane", "ethane")))
    def inserted(eps: float) -> Any:
        return mixture.density_actions(
            300.0, 5000.0, x=(1.0 - eps, eps), observables=(observable,),
            directions=(DensityActionDirection(0.0, 0.0, (-0.01, 0.01)),),
        ).results[0]

    # A neutral insertion is its exact infinite-dilution limit (#73): f(0) = 2 f(eps) - f(2 eps) + O(eps^2).
    support = inserted(0.0)
    assert support.status == PropertyActionStatus.Available
    assert support.value is not None and math.isfinite(support.value)
    assert math.isclose(support.action, 2 * inserted(1e-7).action - inserted(2e-7).action, rel_tol=1e-9)

    partial = mixture.density_actions(
        300.0, 5000.0, x=(0.4, 0.6),
        observables=(PropertyObservable.IdealEnthalpy, observable),
        directions=(DensityActionDirection(1.0, 0.0, (0.0, 0.0)),),
    ).results
    assert partial[0].value is None and partial[0].action is None
    assert partial[0].status == PropertyActionStatus.MissingThermochemistry
    assert partial[1].status == PropertyActionStatus.Available
    assert partial[1].value is not None and partial[1].action is not None
    assert math.isfinite(partial[1].value) and math.isfinite(partial[1].action)

    pure = Pure(Parameters.from_json(path, components=("ethane",))).density_actions(
        300.0, 5000.0, observables=(observable,),
        directions=(DensityActionDirection(1.0),),
    ).results[0]
    endpoint = mixture.density_actions(
        300.0, 5000.0, x=(0.0, 1.0), observables=(observable,),
        directions=(DensityActionDirection(1.0, 0.0, (0.0, 0.0)),),
    ).results[0]
    assert pure.value is not None and pure.action is not None
    assert endpoint.value is not None and endpoint.action is not None
    assert math.isclose(pure.value, endpoint.value, rel_tol=1e-12)
    assert math.isclose(pure.action, endpoint.action, rel_tol=1e-12)


def test_public_action_rejects_invalid_directions() -> None:
    path = parameters_json("gross-2001-methane-ethane", 3)
    model = Mixture(Parameters.from_json(path, components=("methane", "ethane")))
    observable = PropertyObservable.ResidualEnthalpy
    valid = DensityActionDirection(1.0, 0.0, (0.0, 0.0))
    invalid = (
        (valid,) * 4,
        (DensityActionDirection(0.0, 0.0, (0.0,)),),
        (DensityActionDirection(math.inf, 0.0, (0.0, 0.0)),),
        (DensityActionDirection(0.0, 0.0, (0.1, 0.0)),),
    )
    for directions in invalid:
        with pytest.raises(ParameterError):
            model.density_actions(
                300.0, 5000.0, x=(0.4, 0.6),
                observables=(observable,), directions=directions,
            )
    for observables in ((), (observable, observable)):
        with pytest.raises(ParameterError):
            model.density_actions(
                300.0, 5000.0, x=(0.4, 0.6),
                observables=observables, directions=(valid,),
            )

    ionic = Mixture(Parameters.from_json(
        parameters_json("figiel-2025-reference-electrolytes", 3),
        components=("water", "lithium-cation", "chloride-anion"),
    ))
    with pytest.raises(ParameterError, match="charge balance"):
        ionic.density_actions(
            298.15, 55000.0, x=(0.98, 0.01, 0.01), observables=(observable,),
            directions=(DensityActionDirection(0.0, 0.0, (0.0, 0.001, -0.001)),),
        )


@pytest.mark.parametrize("rho, positive", [(19722.398993295436, False), (19722.398993295443, True)])
def test_density_actions_at_cold_liquid_pressure_cancellation(rho: float, positive: bool) -> None:
    # Two representable density steps straddle P = 0. Compare to State on this platform.
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    x = (0.05, 0.95)
    state = model.state(150, rho=rho, x=x)
    o = PropertyObservable
    pressure, z, *logs = model.density_actions(
        150, rho, x=x, observables=[o.Pressure, o.CompressibilityFactor, o.LogFugacityCoefficient],
        directions=[DensityActionDirection(1, 0, (0, 0))],
    ).results
    assert (state.pressure > 0) == positive
    assert pressure.value == pytest.approx(state.pressure, rel=1e-10, abs=0)
    assert z.value == pytest.approx(state.compressibility_factor, rel=1e-10, abs=0)
    assert pressure.action is not None and z.action is not None
    if positive:
        assert state.log_fugacity_coefficient is not None
        assert [row.value for row in logs] == pytest.approx(state.log_fugacity_coefficient, rel=1e-10, abs=0)
        assert all(row.action is not None for row in logs)
    else:
        assert state.log_fugacity_coefficient is None
        assert all(row.status == PropertyActionStatus.CentralPropertyUnavailable
                   and row.value is None and row.action is None for row in logs)


def test_associating_liquid_density_pressure_and_slope() -> None:
    model = Mixture(Parameters.from_json(parameters_json("figiel-yu-held-2025", 3),
                                         components=("water", "sodium-cation", "chloride-anion")))
    x = (0.98, 0.01, 0.01)
    # Numerical control below the reported 1-bar domain. Use the achieved pressure at the returned density.
    with pytest.warns(DomainWarning, match="figiel-298-k-1-bar"):
        liquid = model.state(298.15, P=1.0, x=x, phase="liquid")
        pressure, = model.density_actions(
            298.15, liquid.molar_density, x=x, observables=[PropertyObservable.Pressure],
            directions=[DensityActionDirection(0, 1, (0, 0, 0))],
        ).results
    assert pressure.value == pytest.approx(liquid.pressure, rel=1e-10, abs=0)
    assert pressure.action == pytest.approx(liquid.pressure_density_derivative, rel=1e-10, abs=0)


def test_dense_axes_and_independent_response_availability() -> None:
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    o = PropertyObservable
    x = (0.4, 0.6)
    axes = [DensityActionDirection(molar_density=1, composition=(0, 0)), DensityActionDirection(composition=(1, -1))]
    rows = [o.Pressure, o.LogFugacityCoefficient, o.IsothermalCompressibility, o.IsobaricExpansivity,
            o.JouleThomsonCoefficient, o.SpeedOfSound]
    dense = model.density_derivatives(300, 200, x=x, observables=rows, axes=axes, hessian=True)
    assert dense.units == ["Pa", "1", "1", "1/Pa", "1/K", "K/Pa", "m/s"]
    assert [a.molar_density for a in dense.axes] == [1, 0]
    assert dense.jacobian[0][0].action == pytest.approx(model.state(300, rho=200, x=x).pressure_density_derivative,
                                                       rel=1e-10, abs=0)
    assert [dense.jacobian[i][0].component for i in (1, 2)] == [0, 1]
    assert all(entry.action is not None for row in dense.jacobian[:5] for entry in row)
    assert all(entry.status == PropertyActionStatus.MissingThermochemistry and entry.action is None
               for row in dense.jacobian[5:] for entry in row)
    assert dense.hessian[2][0][1].action == dense.hessian[2][1][0].action
    assert dense.hessian[4][0][1].energy_order == 4 and dense.hessian[4][0][1].action is not None
    assert dense.hessian[6][1][1].status == PropertyActionStatus.MissingThermochemistry
    with pytest.warns(DomainWarning, match="methane-fit-range"):
        outside = model.density_derivatives(301, 200, x=x, observables=[o.Pressure], axes=axes)
    assert outside.domain_violations and outside.jacobian[0][0].action is not None
    with pytest.raises(ParameterError, match="composition balance"):
        model.density_derivatives(300, 200, x=x, observables=rows, axes=[DensityActionDirection(composition=(1, 0))])


def test_factor_requires_the_requested_density_side() -> None:
    model = Mixture(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane", "ethane")))
    x = (0.4, 0.6)
    # Ordinary homogeneous reads can still use the sole liquid root.
    ordinary = model.log_fugacity_amount_jacobian(180, 3e6, x=x, phase="vapor", amount_mol=1)
    a, b = (entry.action for entry in ordinary.jacobian[0])
    assert a is not None and b is not None
    with trace() as captured:
        vapor = model.thermodynamic_factor(180, 3e6, x=x, phase="vapor", amount_mol=1, dependent="ethane")
    assert sum(s.name == "solve_density" for s in captured.spans) == 1
    assert vapor.row_status == [[PropertyActionStatus.DensityUnavailable]] * 2
    assert vapor.gamma == [[None]] and vapor.eos_gauge_rows == [[None], [None]]
    liquid = model.thermodynamic_factor(180, 3e6, x=x, phase="liquid", amount_mol=1, dependent="ethane")
    assert liquid.gamma[0][0] == pytest.approx(1 + x[0] * (a - b), rel=1e-10)


def test_factor_elimination_and_component_order() -> None:
    x = {"methane": 0.4, "ethane": 0.35, "propane": 0.25}
    pairs = {(a, b): 0.0 for a in x for b in x if a < b}
    reference: dict[tuple[str, str], float] = {}
    for ids in (tuple(x), tuple(reversed(x))):
        model = Mixture(Parameters.from_packets(PACKETS, [("feos-gross-sadowski-2001/1", ids)], k_ij=pairs))
        for dependent in x:
            result = model.thermodynamic_factor(300, 487070.6864253928, x=x, phase="vapor", amount_mol=2,
                dependent=dependent, neutral_combinations=[{"methane": 1}])
            axes = tuple(i for i in ids if i != dependent)
            assert result.row_ids == ids and result.axis_ids == axes and result.dependent_ids == (dependent,)
            for j, axis in enumerate(axes):
                assert [row[j] for row in result.chart] == [int(i == axis) - int(i == dependent) for i in ids]
                rows = [row[j] for row in result.eos_gauge_rows]
                assert abs(sum(v for v in rows if v is not None)) < 1e-10
                for i, name in enumerate(ids):
                    value = rows[i]
                    assert value is not None
                    if name != dependent:
                        assert value == result.gamma[axes.index(name)][j]
                    # Reconstruct every column from the first elimination by subtracting two columns.
                    if dependent == "methane" and ids == tuple(x):
                        reference[name, axis] = value
                    expected = reference.get((name, axis), 0.) - reference.get((name, dependent), 0.)
                    assert value == pytest.approx(expected, rel=1e-10, abs=1e-12)
                methane = rows[ids.index("methane")]
                assert methane is not None
                assert result.neutral_actions[0][j] == pytest.approx(methane / x["methane"], rel=1e-10)
    assert abs(reference["propane", "ethane"]) > 1e-4


def test_factor_electroneutral_chart() -> None:
    from tests.native_inputs import aqueous_electrolyte

    model = Mixture(aqueous_electrolyte())
    x = [0.8, 0.1, 0.1]
    salt = [{"s1": 1., "s2": 1.}]
    factor = model.thermodynamic_factor(298.15, 1e5, x=x, phase="liquid", amount_mol=2,
                                        dependent=["s0", "s2"], neutral_combinations=salt)
    assert factor.axis_ids == ("s1",) and factor.chart == [[-2], [1], [1]] and factor.gamma == []
    assert factor.neutral_status == [[PropertyActionStatus.Available]]
    alt = model.thermodynamic_factor(298.15, 1e5, x=x, phase="liquid", amount_mol=4,
                                     dependent=["s1", "s2"], neutral_combinations=salt)
    assert alt.chart == [[1], [-0.5], [-0.5]]
    value = factor.neutral_actions[0][0]
    assert value is not None and alt.neutral_actions[0][0] == pytest.approx(-0.5 * value, rel=1e-10)
    formal = model.thermodynamic_factor(298.15, 1e5, x=x, phase="liquid", amount_mol=2, dependent="s0")
    assert formal.axis_ids == ("s1", "s2") and "EOS single-ion gauge" in formal.basis
    for i, row in enumerate(formal.gamma):
        assert row[0] is not None and row[1] is not None
        assert row[0] + row[1] == pytest.approx(factor.eos_gauge_rows[i+1][0], rel=1e-10)
    with pytest.raises(ValueError, match="charges"):
        model.thermodynamic_factor(298.15, 1e5, x=x, phase="liquid", amount_mol=2, dependent=["s1", "s1"])
    with pytest.raises(ValueError, match="charge neutral"):
        model.thermodynamic_factor(298.15, 1e5, x=x, phase="liquid", amount_mol=2,
                                   dependent=["s0", "s2"], neutral_combinations=[{"s1": 1}])
    with pytest.raises(ValueError, match="positive support"):
        model.thermodynamic_factor(298.15, 1e5, x=[1, 0, 0], phase="liquid", amount_mol=2, dependent="s0")
