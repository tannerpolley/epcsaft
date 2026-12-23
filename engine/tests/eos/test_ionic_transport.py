"""Request-only independent-ion estimates and conditional derivatives."""
import math
from typing import Any

import pytest

from epcsaft import (
    ActiveParameter, DensityActionDirection as Density, Mixture, ParameterError, ParameterFamily,
    Parameters, PressureActionDirection as Pressure, PropertyActionStatus as Status, PropertyObservable as O,
)
from epcsaft.eos import ParameterActionDirection as Delta
from tests.native_inputs import held
from tests.packets import parameters_json

OBS = O.IndependentIonConductivity
X = (0.96, 0.02, 0.02)
D = (0.83012e-9, 1.23344e-9)
POINT = ("synthetic fixed point", (None, *D))
LIMIT = 0.007753347407643282


def test_molar_conductivity_and_order() -> None:
    for cation, charge in (("sodium-cation", 1), ("magnesium-cation", 2)):
        ions = (cation, "chloride-anion")
        fraction = 0.01
        salt = 58000. * fraction
        expected = LIMIT * (charge**2 * D[0] + charge * D[1]) / sum(D)
        for order in (1, -1):
            model = Mixture(Parameters.from_json(parameters_json("held-cameretti-sadowski-2008", 3),
                                                 components=("water", *ions[::order])))
            x = (1.-(1+charge)*fraction, *(fraction, charge*fraction)[::order])
            for factor in (1., 2.):
                point = ("synthetic scaling", (None, *(v*factor for v in D[::order])))
                row = model.density_actions(298., 58000., x=x, phase="liquid", observables=[OBS],
                                            directions=[], ion_diffusivities=point).results[0]
                assert row.status == Status.Available and row.unit == "S/m"
                assert row.form == "independent_ion_estimate" and row.value is not None
                assert row.value / salt == pytest.approx(factor * expected, rel=1e-14, abs=0.)


def test_admission_and_charged_viscosity() -> None:
    model = held()

    def query(point: Any = None, x: tuple[float, ...] = X, phase: str = "liquid",
              dx: tuple[float, ...] | None = None) -> Any:
        return model.density_actions(298., 58000., x=x, phase=phase, observables=[OBS, O.Viscosity],
                                     directions=[] if dx is None else [Density(composition=dx)],
                                     ion_diffusivities=point).results

    estimate, viscosity = query(POINT)
    assert estimate.status == Status.Available
    assert viscosity.status == Status.UnsupportedTransport and viscosity.value is None
    for point in (None, ("missing", (None, D[0], None))):
        row = query(point)[0]
        assert row.value is None and row.status == Status.MissingTransport
    for value in (0., -1., float("nan")):
        row = query(("invalid", (None, value, D[1])))[0]
        assert row.value is None and row.status == Status.InvalidTransportReference
    assert query(("", POINT[1]))[0].status == Status.InvalidTransportReference
    assert query(POINT, phase="vapor")[0].status == Status.UnsupportedTransport
    with pytest.raises(ParameterError, match="charge balance"):
        query(POINT, dx=(-1., 1., 0.))
    with pytest.raises(ParameterError, match="composition balance"):
        query(POINT, dx=(0., 1., 1.))
    with pytest.raises(ParameterError, match="electroneutral"):
        query(POINT, x=(0.97, 0.02, 0.01))
    pure = (1., 0., 0.)
    assert query(x=pure)[0].value == 0.
    row = query(x=pure, dx=(-2., 1., 1.))[0]
    assert row.status == Status.IonicInsertion and row.value == 0. and row.action is None


@pytest.mark.parametrize("pressure", [False, True])
@pytest.mark.parametrize("axis", ["temperature", "coordinate", "salt", "parameter"])
def test_conditional_actions(pressure: bool, axis: str) -> None:
    family = ParameterFamily.DispersionEnergyOverK
    dt = 20. if axis == "temperature" else 0.
    dc = (1e7 if pressure else 5000.) if axis == "coordinate" else 0.
    ds = 0.01 if axis == "salt" else 0.
    de = 10. if axis == "parameter" else 0.
    dx = (-2.*ds, ds, ds)
    params = [Delta(family, [0], de)] if de else []

    def evaluate(h: float, order: int) -> float:
        model = held(("component/water/dispersion_energy_over_k", h*de), (ActiveParameter(family, [0]),))
        x = tuple(v+h*w for v, w in zip(X, dx, strict=True))
        if pressure:
            batch = model.pressure_actions(298.+h*dt, 2e6+h*dc, x=x, phase="liquid", observables=[OBS],
                                           directions=[Pressure(dt, dc, dx, params)]*order, ion_diffusivities=POINT)
        else:
            batch = model.density_actions(298.+h*dt, 58000.+h*dc, x=x, phase="liquid", observables=[OBS],
                                          directions=[Density(dt, dc, dx, params)]*order, ion_diffusivities=POINT)
        row = batch.results[0]
        assert row.status == Status.Available
        if order:
            assert row.diagnostic == "conditional_fixed_diffusivities"
        value = row.action if order else row.value
        assert value is not None
        return value

    scale = evaluate(0., 0)
    for order in (1, 2):
        exact = evaluate(0., order)
        # Centered truncation is O(h²). The floor covers cancellation in the next-lower action.
        for h in (0.002, 0.001):
            fd = (evaluate(h, order-1) - evaluate(-h, order-1))/(2*h)
            assert math.isfinite(fd) and math.isfinite(exact)
            assert abs(fd-exact) <= max(0.05*h*h*max(abs(fd), abs(exact)), 1e-12*scale)
