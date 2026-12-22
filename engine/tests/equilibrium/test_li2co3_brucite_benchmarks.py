"""Pure-water solubility, saturation and reactive enthalpy benchmarks for #616."""

from dataclasses import replace
from importlib import import_module
import json
import math
from typing import Any

import pytest

from epcsaft import GAS_CONSTANT_J_PER_MOL_K as R, ParameterError, equilibrium as eq
from epcsaft.eos import solid_calorics
from tests.equilibrium.pitzer import LN10
from tests.equilibrium.test_calcite import CARBONATE, HYDROXIDE, WATER
from tests.equilibrium.test_halite_enthalpy import Kind, Status, actions, read
from tests.equilibrium.test_halite_sylvite import liquid_molalities, solve
from tests.equilibrium.test_lithium_carbonate_solids import (
    BRU, LI, MG, ZAB, caloric_solid, mineral, reactive, single,
)
from tests.equilibrium.test_scaling_minerals import candidates, check_balance, isolated_law, problem
from tests.native_inputs import HALITE_P as P, HALITE_T as T, same, solid_from_packet
from tests.packets import parameters_json

LLNL = "phreeqc-llnl-brucite"
GRID = (288.15, T, 333.15, 363.15, 368.15)


def crystal(packet: str) -> eq.Solid:
    return solid_from_packet(packet, 2, "brucite") if packet == BRU else mineral(packet)


@pytest.mark.parametrize("packet", [LLNL, BRU])
def test_llnl(packet: str, evidence: Any) -> None:
    solid = crystal(packet)
    assert solid.formula == {MG: 1, HYDROXIDE: 2}
    assert solid.molar_volume_m3_per_mol == 24.6e-6 and solid.reference.reference_pressure_pa == P
    model = single(packet)
    feed = {MG: .0001, HYDROXIDE: .0002}
    pk = {}
    # llnl.dat lines 10684 and 6442, in the original base-10 convention.
    rows = [(-102.8, -.019759, 9018., 38.282, 140.75), (-67.506, -.030619, -1990.1, 28.004, -31.033)]
    for t in (273.15, *GRID, 373.15):
        value, slope = isolated_law(model, problem(t, [solid], feed), evidence)
        expected = derivative = 0.
        for n, (a, b, c, d, e) in enumerate(rows, 1):
            expected += n * (a + b*t + c/t + d*math.log10(t) + e/t**2)
            derivative += n * (b - c/t**2 + d/(LN10*t) - 2*e/t**3)
        same(evidence, f"lnK/{t}", value, LN10 * expected, atol=1e-10, rtol=0.)
        same(evidence, f"slope/{t}", slope, LN10 * derivative, atol=1e-10, rtol=0.)
        pk[t] = -value / LN10
        if t == T:
            # Differentiate the analytical law, not the separate database delta_H fields.
            same(evidence, "brucite/J/mol", R*t*t*slope, -561., atol=.5)
    same(evidence, "McGee-Hostetler/1977/delta-pK", pk[363.15] - pk[T], .22, atol=.17)
    for t in (273., 374.):
        with pytest.raises(ParameterError, match="temperature outside reaction correlation"):
            eq.solve_equilibrium(model, problem(t, [solid], feed))


@pytest.mark.parametrize("packet", [ZAB, BRU])
def test_saturation(packet: str, evidence: Any) -> None:
    solid, model = crystal(packet), single(packet)
    p = solid.reference.reference_pressure_pa
    assert p is not None
    ions, counts = ((LI, CARBONATE), (2, 1)) if packet == ZAB else ((MG, HYDROXIDE), (1, 2))
    for t in GRID:
        for m in (1e-5, .5 if packet == ZAB else .01):
            feed = {i: m * v for i, v in solid.formula.items()}
            # Use the model's water mass (18.0153 g/mol for Li, 18.01528 for Mg).
            target = replace(problem(t, [solid], feed, p),
                             feed=eq.Amounts({WATER: 1 / model.parameters.molar_masses[0], **feed}))
            # check_balance enforces SI < 0 for absence and both complementarity limits for presence.
            state = check_balance(model, target, evidence, f"{packet}/{t}/{m}")
            if m == 1e-5:
                assert state.solid_amounts[0] == 0
                continue
            assert state.solid_amounts[0] > 0
            pinned = replace(target, solids=[replace(solid, amount=eq.Pinned(0.))])
            fixed = solve(model, pinned, evidence, f"pinned/{t}")
            si, = fixed.solid_affinity_decades
            assert fixed.solid_amounts[0] == 0 and si > 0
            ref = model.reference(t, p, solvent_fractions=(1., 0., 0.), ions=ions, stoichiometry=counts)
            lng = ref.activity(m).mean_ionic_log_molality_scale
            lnq = sum(n * (math.log(n*m) + lng) for n in counts)
            lnk, slope = isolated_law(model, target, evidence)
            same(evidence, f"SI/{t}", si, (lnq - lnk) / LN10, atol=1e-9, rtol=0.)
            if packet == ZAB and t == T:
                same(evidence, "zabuyelite/J/mol", R*t*t*slope, -17201., atol=.5)


@pytest.mark.parametrize("packet", [LLNL, BRU, "phreeqc-brucite"])
def test_magnesium(packet: str, evidence: Any) -> None:
    # Lambert & Clever, IUPAC SDS 52 (1992), p. 50, Travers & Nouvel trend up to 373 K.
    model, solid = single(packet), crystal(packet)
    dissolved = []
    for t in GRID:
        target = problem(t, [solid], {MG: .01, HYDROXIDE: .02})
        state = check_balance(model, target, evidence, f"{packet}/{t}")
        assert state.solid_amounts[0] > 0
        dissolved.append(liquid_molalities(state)[1])
    evidence.observe(packet, temperatures=GRID, mg_mol_kg=dissolved)
    for low, high in zip(dissolved[1:], dissolved[2:]):
        assert high > low if packet == "phreeqc-brucite" else high < low


@pytest.mark.parametrize("hydrolysis", [False, True])
def test_lithium(hydrolysis: bool, evidence: Any) -> None:
    # Ge et al., Molecules 30 (2025) 3617, Table 3, this work (77.3 kPa).
    ge = dict(zip((293.15, 303.15, 313.15, 323.15, 333.15, 343.15, 353.15),
                  (.1838, .1689, .1571, .1464, .1374, .1291, .1168), strict=True))
    # Cheng et al. (2013), Table 5, m1 column, mol/kg H2O.
    cheng = {T: .17353, 363.15: .10622}
    case = import_module("tests.cases.li-bicarbonate.model").case
    previous = math.inf
    # R2 starts at 293.15 K. Keep the same 1 bar model pressure throughout the series.
    for t in sorted(set(ge) | set(cheng) | {368.15} | (set() if hydrolysis else {288.15})):
        model, target = case(t, 1e5, carbonate=.5, co2=0., reactive=hydrolysis)
        target = replace(target, phases=target.phases[:1], solids=[mineral(ZAB)])
        state = solve(model, target, evidence, f"Li2CO3/{t}")
        assert state.solid_amounts[0] > 0
        x = state.mole_fractions
        m = x[model.component_ids.index(LI)] / (2 * x[0] * model.parameters.molar_masses[0])
        if t in ge or t in cheng:
            source, measured = ("Ge", ge[t]) if t in ge else ("Cheng", cheng[t])
            deviation = 100 * (m / measured - 1)
            evidence.compare(f"{source}/{t}", m, measured, hydrolysis=hydrolysis, deviation_pct=deviation)
            # Regression on signed model bias, not an experimental tolerance.
            if t in cheng:
                expected = {T: (-8.17, -7.70), 363.15: (-33.38, -29.39)}[t][int(hydrolysis)]
                assert deviation == pytest.approx(expected, abs=.005)
        assert 0 < m < previous
        previous = m


@pytest.mark.parametrize("t", [288.15, T, 333.15, 368.15])
@pytest.mark.parametrize(("li", "mg", "expected"), [
    (.001, 1e-6, [False, False]), (.001, .01, [False, True]), (.5, .01, [True, True]),
])
def test_two_solids(t: float, li: float, mg: float, expected: list[bool], evidence: Any) -> None:
    feed = {LI: 2*li, CARBONATE: li, MG: mg, HYDROXIDE: 2*mg}
    state = candidates(feed, [mineral(ZAB), crystal(BRU)], t, evidence)
    assert [n > 0 for n in state.solid_amounts] == expected


def shomate(packet: str) -> eq.Solid:
    row, = json.loads(parameters_json(packet, 2 if packet == BRU else 1).read_text())["solids"]
    return replace(crystal(packet), amount=eq.Free(),
                   calorics=solid_calorics(row["intervals"], row["standard_pressure_Pa"]))


@pytest.mark.parametrize(("nasa", "t"), [(False, T), (False, 333.15), (False, 368.),
                                        (True, 300.), (True, 333.15), (True, 368.)])
def test_reactive_enthalpy(nasa: bool, t: float, evidence: Any) -> None:
    solids = [shomate(ZAB), shomate(BRU)]
    records = [caloric_solid(packet, nasa, t, 1e5) for packet in (ZAB, BRU)]
    if nasa:
        for i, (solid, _, _) in enumerate(records):
            solids[i] = replace(solids[i], calorics=solid.calorics)
    model, target = reactive(t, solids, 1e5)
    direction = eq.SolvedStateActionDirection(float(t != 300.), 0., [0.] * len(model.component_ids), [])
    obs = [eq.SolvedStateObservable(Kind.PhaseEnthalpy, 0)]
    obs.extend(eq.SolvedStateObservable(k, i) for k in (Kind.SolidEnthalpy, Kind.SolidAmount) for i in (0, 1))

    def evaluate(temp: float) -> list[Any]:
        request = replace(target, T=temp)
        state = solve(model, request, evidence, f"H/{temp}")
        return actions(model, request, state, obs, direction)

    values = evaluate(t)
    for i, packet in enumerate((ZAB, BRU)):
        h_total, amount = values[1+i], values[3+i]
        n = read(amount)
        assert n > 0
        h = read(h_total)/n
        _, expected_h, expected_cp = records[i]
        same(evidence, f"{packet}/H", h, expected_h, atol=1e-5, rtol=0.)
        if t == 300.:  # NASA lower endpoint has no two-sided derivative.
            continue
        cp = (read(h_total, True) - h*read(amount, True))/n
        same(evidence, f"{packet}/Cp", cp, expected_cp, atol=1e-8, rtol=0.)
        if t == T:
            # JANAF C-076 and H-057. Allow the Shomate fit residuals at 298.15 K.
            same(evidence, f"{packet}/JANAF-H", h, (-1216038., -924664.)[i], atol=50.)
            same(evidence, f"{packet}/JANAF-Cp", cp, (96.232, 77.249)[i], atol=.05)
    if t != 300.:
        dt = .01
        fd = (read(evaluate(t+dt)[0]) - read(evaluate(t-dt)[0])) / (2*dt)
        same(evidence, "phase/dH/dT", read(values[0], True), fd, atol=0., rtol=1e-6)


@pytest.mark.parametrize("packet", [ZAB, BRU])
def test_below_shomate(packet: str, evidence: Any) -> None:
    solid, model = shomate(packet), single(packet)
    target = problem(288.15, [solid], {i: .5*v for i, v in solid.formula.items()})
    state = solve(model, target, evidence, packet)
    item, = actions(model, target, state, [eq.SolvedStateObservable(Kind.SolidEnthalpy, 0)])
    assert item.status == Status.OutsideInterval
