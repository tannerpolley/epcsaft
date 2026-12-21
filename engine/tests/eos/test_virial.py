"""Gross2001/2002 neutral virials, independently evaluated with teqp 0.23.2 and Clapeyron 0.6.29.

Hydrocarbons: teqp get_Bnvir(3) at zero density. Water 2B: ForwardDiff of
Clapeyron a_res in 256-bit arithmetic at 1e-20 and 1e-30 mol/m³ (identical
rounded coefficients), plus its public second_virial_coefficient. Parameters
are Gross2001 Table 2 and Gross2002 water, constant sigma, all k_ij=l_ij=0.
"""
import csv
from pathlib import Path

import pytest

from epcsaft import ActiveParameter, Mixture, ParameterFamily, Pure, VirialParameterStatus
from tests.native_inputs import aqueous_electrolyte, parameters

ROWS = list(csv.DictReader((Path(__file__).parents[1] / "fixtures/neutral-virial.csv").open()))
SPECIES = {"Methane": (16.04, 1., 3.7039, 150.03), "Propane": (44.1, 2.002, 3.6184, 208.11),
           "Water2B": (18.01528, 1.0656, 3.0007, 366.51)}


def model(name: str) -> Mixture:
    names = name.split("+")
    pairs = [("k_ij", (0, 1), 0.)] if len(names) == 2 else []
    if "Water2B" in names:
        pairs += [("association_energy_over_k", (0, 1), 2500.7), ("association_volume", (0, 1), .034868)]
    p = parameters([SPECIES[n] for n in names], pairs,
                   sites=([names.index("Water2B")] * 2, [1, 1]) if "Water2B" in names else ([], []))
    return Pure(p) if len(names) == 1 else Mixture(p)


@pytest.mark.parametrize("row", ROWS, ids=lambda r: f"{r['model']}-{r['T']}")
def test_neutral_virials_match_independent_models(row: dict[str, str]) -> None:
    fluid = model(row["model"])
    v = fluid.virial_coefficients(float(row["T"]), None if isinstance(fluid, Pure) else [.5, .5])
    extended = fluid.virial_coefficients(float(row["T"]), None if isinstance(fluid, Pure) else [.5, .5], fourth=True)
    assert v.fourth is None and extended.fourth is not None
    assert (extended.second, extended.third) == (v.second, v.third)
    for value, ref, floor in [(v.second, float(row["B"]), 1e-12), (v.third, float(row["C"]), 1e-16),
                              (v.second, float(row["B_callable"]), 1e-12)]:
        assert abs(value - ref) <= max(1e-8 * abs(ref), floor)


def test_water_virial_remainder_and_admission() -> None:
    water = model("Water2B")
    v = water.virial_coefficients(300.)
    previous = float("inf")
    for rho in (1., .1, .01, .001):
        z = water.state(300., rho=rho).compressibility_factor
        remainder = abs((z - 1. - v.second * rho - v.third * rho**2) / rho**2)
        assert remainder < previous
        previous = remainder
    assert previous < 1e-10
    with pytest.raises(ValueError):
        water.state(300., rho=0.)
    for temperature in (0., -1., float("nan"), float("inf")):
        with pytest.raises(ValueError):
            water.virial_coefficients(temperature)
    mixture = model("Methane+Propane")
    face = mixture.virial_coefficients(300., [1., 0.])
    pure = model("Methane").virial_coefficients(300.)
    assert face.second == pure.second and face.third == pure.third
    for x in ([.2, .2], [1.1, -.1], [float("nan"), 0.]):
        with pytest.raises(ValueError):
            mixture.virial_coefficients(300., x)
    charged = Mixture(aqueous_electrolyte())
    for x in ([.98, .01, .01], [1., 0., 0.]):
        with pytest.raises(ValueError, match="charged declaration is nonanalytic"):
            charged.virial_coefficients(300., x, fourth=True, parameter_columns=True)


@pytest.mark.parametrize("family", ["dipole", "quadrupole"])
def test_polar_third_virial_retains_three_body_term(family: str) -> None:
    # A finite-density verification of the second Taylor coefficient catches the
    # zero-center Padé branch that used to preserve only the two-body C term.
    if family == "dipole":
        from tests.eos.test_dipolar import _model
        names = ("acetone",)
    else:
        from tests.eos.test_quadrupolar import _model
        names = ("carbon-dioxide",)
    polar, unpolar = _model(names, True), _model(names, False)
    a, b = polar.virial_coefficients(300.), unpolar.virial_coefficients(300.)
    first, second = a.second - b.second, a.third - b.third
    errors = []
    for rho in (1., .1, .01):
        value = polar.state(300., rho=rho).dipolar
        estimate = 2. * (value / rho - first) / rho
        errors.append(abs(estimate / second - 1.))
    assert errors[-1] < 1e-4 and errors[-1] < errors[0] / 50.
    # An absent polar species must not activate an undefined quotient on a face.
    if family == "dipole":
        face = _model(("acetone", "n-pentane"), True).virial_coefficients(300., [0., 1.], fourth=True)
        plain = _model(("acetone", "n-pentane"), False).virial_coefficients(300., [0., 1.], fourth=True)
    else:
        face = _model(("carbon-dioxide", "methane"), True).virial_coefficients(300., [0., 1.], fourth=True)
        plain = _model(("carbon-dioxide", "methane"), False).virial_coefficients(300., [0., 1.], fourth=True)
    assert face.second == plain.second and face.third == plain.third and face.fourth == plain.fourth


def _action_fluid(name: str) -> tuple[Mixture, list[float] | None]:
    if name in SPECIES or "+" in name:
        return model(name), None if "+" not in name else [.3, .7]
    from tests.eos.test_dipolar import _model as dipolar
    from tests.eos.test_quadrupolar import _model as quadrupolar
    return (dipolar if name == "dipole" else quadrupolar)(("acetone", "n-pentane") if name == "dipole" else ("carbon-dioxide", "methane"), True), [.3, .7]


@pytest.mark.parametrize("name", ["Methane", "Methane+Propane", "Water2B+Methane", "dipole", "quadrupole"])
@pytest.mark.parametrize("dT, dx, steps", [(1., None, (.5, .1, .02)), (0., [1., -1.], (1e-2, 2e-3, 4e-4)),
                                           (.7, [.5, -.5], (.04, .008, .0016))])
def test_virial_actions_converge_to_central_differences(name: str, dT: float, dx: list[float] | None, steps: tuple[float, ...]) -> None:
    """Exact B and C actions against central differences: the difference shrinks as step squared."""
    # Association raises the centered-difference truncation term, requiring smaller steps.
    if name == "Water2B+Methane" and dx is not None:
        steps = tuple(s * (0.5 if dT == 0.0 else 0.25) for s in steps)
    fluid, x = _action_fluid(name)
    if dx is not None and x is None:
        pytest.skip("pure fluid has no composition direction")
    exact = fluid.virial_coefficient_actions(300., x, temperature_direction=dT, composition_direction=dx)
    value = fluid.virial_coefficients(300., x)
    assert (exact.second, exact.third) == (value.second, value.third)

    def at(s: float) -> tuple[float, float]:
        v = fluid.virial_coefficients(300. + s * dT, x if dx is None else [a + s * d for a, d in zip(x or [], dx)])
        return v.second, v.third
    for k, action in enumerate((exact.second_action, exact.third_action)):
        for s in steps:
            assert abs((at(s)[k] - at(-s)[k]) / (2 * s) - action) <= 3e-4 * (s / steps[0]) ** 2 * abs(action)


def test_virial_parameter_column_order_and_support() -> None:
    fluid = Mixture(parameters([(16.04, 1., 3.7039, 0.), SPECIES["Propane"]], [("k_ij", (0, 1), 0.)]),
                    active_parameters=[ActiveParameter(ParameterFamily.DispersionEnergyOverK, [0]),
                                       ActiveParameter(ParameterFamily.SigmaConstant, [1])])
    assert fluid.virial_coefficients(300., [.5, .5]).parameter_columns == []
    singular, regular = fluid.virial_coefficients(300., [.5, .5], parameter_columns=True).parameter_columns
    assert singular.status == VirialParameterStatus.UnlikeEnergyRoot
    assert singular.second is None and singular.third is None
    assert regular.status == VirialParameterStatus.Available
    assert regular.second is not None and regular.third is not None
    absent = fluid.virial_coefficients(300., [0., 1.], parameter_columns=True).parameter_columns[0]
    assert absent.status == VirialParameterStatus.Available
    assert absent.second == absent.third == 0.


def test_dq35_pure_coefficients() -> None:
    """#466 Addendum 1 A3 at m=1 and epsilon/k=T, including the signed triplet."""
    import math
    from epcsaft import Parameters
    from tests.eos.test_multipole_mixtures import BOTH, DD, QQ, DQ, document, select
    from tests.eos.test_quadrupolar import AVOGADRO, BOLTZMANN, DEBYE, EPS0

    s = 3.5
    d = s * (1 - .12 * math.exp(-3))
    bridge = DEBYE**2 / (4 * math.pi * EPS0 * BOLTZMANN * 1e-30)
    dipole, quad = bridge / (300 * s**3), 4 * bridge / (300 * s**5)
    c = -9 * math.pi / 4 * s**3 * dipole * quad
    u = c * (.697094963 - .484038322)
    du = c * (-.633554144 + 1.970405465) * math.pi * d**3 / 6
    v = math.pi**2 * .795009692 * s**6 * dipole * quad * (dipole + 1.1937350 * quad)
    scale = AVOGADRO * 1e-30
    both, dd, qq, none = (Pure(Parameters.from_mapping(select(document(BOTH), family))).virial_coefficients(300.)
                          for family in (DQ, DD, QQ, "none"))
    assert both.second - dd.second - qq.second + none.second == pytest.approx(scale*u, rel=1e-10, abs=0)
    assert both.third - dd.third - qq.third + none.third == pytest.approx(2*scale**2*(du+v), rel=1e-10, abs=0)


@pytest.mark.parametrize("host", [0, 1])
def test_dq35_third_virial_insertion(host: int) -> None:
    from epcsaft import Parameters
    from tests.eos.test_multipole_mixtures import D, Q, DD, QQ, DQ, document, select

    models = [Mixture(Parameters.from_mapping(select(document(D, Q), family))) for family in (DQ, DD, QQ, "none")]
    x, dx = ([1., 0.], [-1., 1.]) if host == 0 else ([0., 1.], [1., -1.])
    actions = [m.virial_coefficient_actions(330., x, composition_direction=dx).third_action for m in models]
    exact = actions[0] - actions[1] - actions[2] + actions[3]
    slopes = []
    for h in (1e-4, 5e-5, 2.5e-5):
        z = [a + h*b for a, b in zip(x, dx, strict=True)]
        both, dd, qq, none = (m.virial_coefficients(330., z).third for m in models)
        slopes.append((both - dd - qq + none) / h)
    coarse, fine = 2*slopes[1] - slopes[0], 2*slopes[2] - slopes[1]
    assert abs(fine - coarse) < 1e-7 * abs(fine)
    assert exact == pytest.approx(fine, rel=1e-7, abs=0)


def test_dq35_virial_temperature_actions_and_vacuum_approach() -> None:
    """#466 A5: DQ temperature derivatives of B2/B3 and finite-density vacuum approach."""
    from epcsaft import Parameters
    from tests.eos.test_multipole_mixtures import D, Q, DD, QQ, DQ, document, select

    models = [Mixture(Parameters.from_mapping(select(document(D, Q), family))) for family in (DQ, DD, QQ, "none")]
    t0, x = 330., [.2, .8]
    actions = [m.virial_coefficient_actions(t0, x, temperature_direction=1.) for m in models]
    db2_exact = actions[0].second_action - actions[1].second_action - actions[2].second_action + actions[3].second_action
    db3_exact = actions[0].third_action - actions[1].third_action - actions[2].third_action + actions[3].third_action
    b2_slopes, b3_slopes = [], []
    for h in (.2, .1, .05):
        plus = [m.virial_coefficients(t0 + h, x) for m in models]
        minus = [m.virial_coefficients(t0 - h, x) for m in models]
        b2_p = plus[0].second - plus[1].second - plus[2].second + plus[3].second
        b2_m = minus[0].second - minus[1].second - minus[2].second + minus[3].second
        b3_p = plus[0].third - plus[1].third - plus[2].third + plus[3].third
        b3_m = minus[0].third - minus[1].third - minus[2].third + minus[3].third
        b2_slopes.append((b2_p - b2_m) / (2 * h))
        b3_slopes.append((b3_p - b3_m) / (2 * h))
    for exact, slopes in ((db2_exact, b2_slopes), (db3_exact, b3_slopes)):
        coarse, fine = (4*slopes[1] - slopes[0]) / 3, (4*slopes[2] - slopes[1]) / 3
        assert abs(fine - coarse) < 1e-8 * abs(fine)
        assert exact == pytest.approx(fine, rel=1e-8, abs=0)

    # Finite-density approach to vacuum: a_dq^r / rho -> B2_dq and 2*(a_dq^r - B2_dq*rho) / rho^2 -> B3_dq.
    virials = [m.virial_coefficients(t0, x) for m in models]
    b2_dq = virials[0].second - virials[1].second - virials[2].second + virials[3].second
    b3_dq = virials[0].third - virials[1].third - virials[2].third + virials[3].third
    b2_est, b3_est = [], []
    for rho in (2., 1., .5):
        a = [m.state(t0, rho=rho, x=x).residual_helmholtz for m in models]
        da_dq = a[0] - a[1] - a[2] + a[3]
        b2_est.append(da_dq / rho)
        b3_est.append(2 * (da_dq - b2_dq * rho) / (rho * rho))
    b2_coarse, b2_fine = 2*b2_est[1] - b2_est[0], 2*b2_est[2] - b2_est[1]
    b3_coarse, b3_fine = 2*b3_est[1] - b3_est[0], 2*b3_est[2] - b3_est[1]
    assert abs(b2_fine - b2_coarse) < 1e-8 * abs(b2_fine)
    assert abs(b3_fine - b3_coarse) < 1e-7 * abs(b3_fine)
    assert b2_fine == pytest.approx(b2_dq, rel=1e-8, abs=0)
    assert b3_fine == pytest.approx(b3_dq, rel=1e-7, abs=0)
