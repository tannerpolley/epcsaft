"""Installed native characteristic traces and parameter-domain evidence."""
import pytest

from epcsaft import DomainWarning, Mixture, Parameters, Pure
from epcsaft.equilibrium import CharacteristicCause, CharacteristicCurve, Continuation, trace_characteristic
from tests.native_inputs import aqueous_electrolyte
from tests.packets import parameters_json


@pytest.mark.parametrize(("curve", "lo", "hi"), [
    (CharacteristicCurve.Zeno, 500., 550.),
    (CharacteristicCurve.Boyle, 500., 550.),
    (CharacteristicCurve.Charles, 1000., 1100.),
])
def test_methane_vacuum_trace_retains_extrapolations(curve: CharacteristicCurve, lo: float, hi: float) -> None:
    methane = Pure(Parameters.from_json(parameters_json("gross-2001-methane-ethane", 3), components=("methane",)))
    with pytest.warns(DomainWarning, match="methane-fit-range"):
        trace = trace_characteristic(
            methane, curve, scales=(300., 10000.), lower=(300., 0.), upper=(1200., 1000.),
            start=(lo, 0.), end=(hi, 0.), direction=(0., 1.),
            options=Continuation(initial_step=.025, minimum_step=1e-6, max_steps=100, max_retries_per_step=12),
        )
    assert trace.cause == CharacteristicCause.Bound and trace.points[-1].molar_density == 1000.
    assert lo < trace.points[0].temperature < hi and trace.points[0].molar_density == 0.
    assert trace.domain_violations and {v.row for v in trace.domain_violations} == set(range(len(trace.points)))
    for v in trace.domain_violations:
        assert v.value == trace.points[v.row].temperature and v.bound == 300.
    # A verified positive-density seed can return to the same analytic vacuum face.
    seed = trace.points[-1]
    with pytest.warns(DomainWarning):
        reverse = trace_characteristic(
            methane, curve, scales=trace.request.scales, lower=trace.request.lower, upper=trace.request.upper,
            start=(seed.temperature, seed.molar_density), direction=(0., -1.), options=trace.request.options,
        )
    assert reverse.cause == CharacteristicCause.Bound and reverse.points[-1].molar_density == 0.
    assert reverse.points[-1].temperature == pytest.approx(trace.points[0].temperature, rel=1e-10)


def test_charged_declaration_refused_even_on_neutral_face() -> None:
    with pytest.raises(ValueError, match="charged declaration"):
        trace_characteristic(
            Mixture(aqueous_electrolyte()), CharacteristicCurve.Amagat, x=[1., 0., 0.],
            scales=(300., 10000.), lower=(290., 0.), upper=(310., 32000.), start=(300., 25000.), end=(300., 32000.),
            direction=(1., 0.), options=Continuation(initial_step=.01, minimum_step=.001, max_steps=4, max_retries_per_step=2),
        )
