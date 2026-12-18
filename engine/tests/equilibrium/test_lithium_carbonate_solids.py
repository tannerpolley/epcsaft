"""Wang Li2CO3 and PHREEQC Mg(OH)2 dissolution and solid caloric closure."""

import csv
from dataclasses import replace
import json
import math
from pathlib import Path
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R, IdealCorrelation, IdealInterval, IdealNASA9, Mixture,
    ParameterError, Parameters, ThermochemistryPacket, ThermochemistryRecord, equilibrium as eq,
)
from epcsaft.eos import solid_calorics
from tests.equilibrium.pitzer import LN10
from tests.equilibrium.test_calcite import BICARBONATE, CARBONATE, HYDRONIUM, HYDROXIDE, WATER
from tests.equilibrium.test_halite_enthalpy import Kind, Status, actions, read
from tests.equilibrium.test_halite_sylvite import liquid_amounts, solve
from tests.equilibrium.test_scaling_minerals import candidates, check_balance, held_model, isolated_law, problem
from tests.native_inputs import HALITE_P as P, HALITE_T as T, same, solid_from_packet
from tests.packets import PACKETS, parameters_json

CASE = Path(__file__).parents[1] / "cases/li-bicarbonate"
LI, MG, CO2 = "lithium-cation", "magnesium-cation", "carbon-dioxide"
ZAB, BRU = "nist-janaf-1998-zabuyelite", "nist-janaf-1998-brucite"
TEMPERATURES = (288.15, T, 313.15, 333.15, 353.15, 363.15, 368.15)


def mineral(packet: str) -> eq.Solid:
    return solid_from_packet(packet, 1, packet.split("-")[-1])


def single(packet: str) -> Mixture:
    if packet == ZAB:
        return Mixture(Parameters.from_json(CASE / "parameters.json", components=[WATER, LI, CARBONATE]))
    return held_model({MG: 1., HYDROXIDE: 2.})


@pytest.mark.parametrize("packet", [ZAB, BRU, "phreeqc-brucite"])
def test_dissolution(packet: str, evidence: Any) -> None:
    solid = mineral(packet)
    path = parameters_json(packet, 1)
    source = json.loads((path.parents[1] / "sources/source-locators.json").read_text())
    document = json.loads(path.read_text())
    assert len(document["solids"]) == 1 and not document.get("components")
    formula = {LI: 2, CARBONATE: 1} if packet == ZAB else {MG: 1, HYDROXIDE: 2}
    assert list(solid.formula.items()) == list(formula.items())
    assert solid.molar_volume_m3_per_mol == (3.5196045480201195e-5 if packet == ZAB else 24.6e-6)
    assert solid.reference.reference_pressure_pa == (1e5 if packet == ZAB else P)
    bounds = (283.15, 368.15) if packet == ZAB else (273.15, 373.15)
    assert solid.correlation is not None
    assert (solid.correlation.temperature_min, solid.correlation.temperature_max) == bounds
    model = single(packet)
    feed = {i: v * 1e-4 for i, v in formula.items()}
    for t in TEMPERATURES:
        value, slope = isolated_law(model, problem(t, [solid], feed), evidence)
        if packet == ZAB:
            row = source["wang-2018"]
            expected = row["k1"] + row["k2"] / t + row["k3"] * math.log(t) + row["k4"] * t
            derivative = -row["k2"] / t**2 + row["k3"] / t + row["k4"]
            assert slope < 0
            if t == T:
                assert value == pytest.approx(-6.97910845, abs=5e-9)
        else:
            row = source["phreeqc-pitzer"]["phases"]["brucite"]
            dh = float(row["delta_h_kcal_per_mol"]) * 4184
            expected = LN10 * float(row["log_k"]) - dh / R * (1 / t - 1 / T)
            derivative = dh / R / t**2
            if t == T:
                assert value / LN10 == pytest.approx(-10.88, abs=1e-10)
        same(evidence, f"{packet}/lnK/{t}", value, expected, atol=1e-10, rtol=0.)
        same(evidence, f"{packet}/slope/{t}", slope, derivative, atol=1e-10, rtol=0.)
    for t in (bounds[0] - 1, bounds[1] + 1):
        with pytest.raises(ParameterError, match="temperature outside reaction correlation"):
            eq.solve_equilibrium(model, problem(t, [solid], feed))


@pytest.mark.parametrize("packet", [ZAB, BRU])
def test_solubility(packet: str, evidence: Any) -> None:
    model, solid = single(packet), mineral(packet)
    assert solid.reference.reference_pressure_pa is not None
    with (CASE / "wang.csv").open() as stream:
        wang = {float(row["temperature_k"]): float(row["li2co3_mol_kg"]) for row in csv.DictReader(stream)
                if row["series"] == "Wang2018 water"}
    previous = math.inf
    for t in TEMPERATURES:
        for m in (1e-5, .5 if packet == ZAB else .01):
            feed = {i: v * m for i, v in solid.formula.items()}
            target = problem(t, [solid], feed, solid.reference.reference_pressure_pa)
            state = check_balance(model, target, evidence, f"{packet}/{t}/{m}")
            n, = state.solid_amounts
            _, cation, anion = liquid_amounts(state)
            if m == 1e-5:
                assert n == 0
                continue
            assert n > 0
            if packet == ZAB:
                assert anion < previous
                previous = anion
                # Without carbonate hydrolysis the model underpredicts Wang Table 5.
                # Lock the signed deviations (percentage points) separately from the trend.
                if t in (T, 333.15, 363.15):
                    deviation = 100 * (anion / wang[t] - 1)
                    same(evidence, f"Wang/{t}", deviation, {T: -8.31, 333.15: -28.17, 363.15: -33.24}[t],
                         atol=.005, rtol=0., molality=anion, experiment=wang[t])
            else:
                assert 2 * cation == pytest.approx(anion, abs=1e-10)
                if t == T:
                    assert cation == pytest.approx(1.6096e-4, rel=.1)


@pytest.mark.parametrize(("li2co3", "mgoh2", "expected"), [
    (.001, 1e-6, [False, False]), (.001, .01, [False, True]), (.5, .01, [True, True]),
])
def test_candidates(li2co3: float, mgoh2: float, expected: list[bool], evidence: Any) -> None:
    feed = {LI: 2 * li2co3, CARBONATE: li2co3, MG: mgoh2, HYDROXIDE: 2 * mgoh2}
    state = candidates(feed, [mineral(ZAB), mineral(BRU)], T, evidence)
    assert [n > 0 for n in state.solid_amounts] == expected


def caloric_solid(packet: str, nasa: bool, t: float, pressure: float) -> tuple[eq.Solid, float, float]:
    solid = mineral(packet)
    if nasa:
        path = PACKETS / "nasa-cea-condensed-thermochemistry/1/parameters/nasa9-condensed-records.json"
        data = json.loads(path.read_text())
        name = "Li2CO3(cr)#1" if packet == ZAB else "Mg(OH)2(cr)#1"
        row = next(r for r in data["condensed_records"] if r["condensed_id"] == name)["intervals"][0]
        p0, gas = data["standard_pressure_Pa"], data["gas_constant_J_per_mol_K"]
        form = IdealNASA9([v * gas / R for v in row["coefficients"]])
        intervals = [IdealInterval(row["lower_K"], row["upper_K"], True, False, IdealCorrelation(form, p0))]
        a, b, c, d, e, f, g, h, _ = row["coefficients"]
        enthalpy = gas * (-a/t + b*math.log(t) + c*t + d*t**2/2 + e*t**3/3 + f*t**4/4 + g*t**5/5 + h)
        cp = gas * (a/t**2 + b/t + c + d*t + e*t**2 + f*t**3 + g*t**4)
    else:
        record, = json.loads(parameters_json(packet, 1).read_text())["solids"]
        p0 = record["standard_pressure_Pa"]
        intervals = solid_calorics(record["intervals"], p0)
        a, b, c, d, e, f, _, _ = record["intervals"][0]["coefficients"]
        u = t / 1000
        enthalpy = 1000 * (a*u + b*u**2/2 + c*u**3/3 + d*u**4/4 - e/u + f)
        cp = a + b*u + c*u**2 + d*u**3 + e/u**2
    corrected = enthalpy + solid.molar_volume_m3_per_mol * (pressure - p0)
    return replace(solid, amount=eq.Free(), calorics=intervals), corrected, cp


def reactive(t: float, solids: list[eq.Solid], pressure: float) -> tuple[Mixture, eq.Problem]:
    gas = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-ideal-gas/2/parameters/nasa9-records.json").select([WATER, CO2])
    ions = {LI: 2., CARBONATE: 1., MG: 1., HYDROXIDE: 2., BICARBONATE: 1., HYDRONIUM: 1.}
    thermal = ThermochemistryRecord(gas.standard_pressure, [*gas.component_intervals, *[[] for _ in ions]])
    ratios = {CO2: 1., **ions}
    model = held_model(ratios, thermal)
    reactions = [eq.Reaction(row["stoichiometry"], name=row["name"],
                             correlation=eq.ReactionLogPolynomial(**row["correlation"]),
                             reference=eq.ReactionReference(getattr(eq.ReferenceSourceBasis, row["reference"]["source_basis"]), None))
                 for row in json.loads((CASE / "reactions.json").read_text())]
    target = eq.Problem(T=t, P=pressure, phases=[eq.Phase("L", kind="liquid")], solids=solids, reactions=reactions,
                        feed=eq.Molalities({LI: 1., CARBONATE: .5, MG: .01, HYDROXIDE: .02, CO2: .01},
                                           solvent=(WATER,), solvent_mass_kg=1.),
                        neutral_reference=eq.NeutralReference(solvent=WATER, solute_molality_ratios=ratios,
                                                              standard_molality_mol_per_kg=1.))
    return model, target


@pytest.mark.parametrize(("nasa", "t"), [(False, T), (False, 313.15), (False, 333.15), (False, 363.15), (False, 368.),
                                        (True, 300.), (True, 368.)])
def test_caloric_completion(nasa: bool, t: float, evidence: Any) -> None:
    pressure = P if t in (T, 300.) else 1e6
    records = [caloric_solid(packet, nasa, t, pressure) for packet in (ZAB, BRU)]
    model, target = reactive(t, [r[0] for r in records], pressure)
    # NASA9 starts at 300 K. Only the value is defined for a two-sided request there.
    direction = eq.SolvedStateActionDirection(0. if t == 300. else 1., 0., [0.] * len(model.component_ids), [])
    phase = eq.SolvedStateObservable(Kind.PhaseEnthalpy, 0)
    obs = [phase, *(eq.SolvedStateObservable(Kind.SolidEnthalpy, i) for i in (0, 1))]
    obs.extend(eq.SolvedStateObservable(Kind.SolidAmount, i) for i in (0, 1))

    def evaluate(temp: float) -> list[Any]:
        request = replace(target, T=temp)
        state = solve(model, request, evidence, f"caloric/{temp}")
        return actions(model, request, state, obs, direction)

    liquid, zab, bru, nz, nb = evaluate(t)
    crystals = [zab, bru]
    evidence.observe("liquid", temperature=t, enthalpy=read(liquid), cp=read(liquid, True) if t != 300. else None)
    for i, (crystal, (solid, h, cp)) in enumerate(zip(crystals, records, strict=True)):
        amount = (nz, nb)[i]
        n = read(amount)
        assert n > 0
        # Free solids move with T. Remove h dn/dT to isolate n Cp.
        same(evidence, f"{solid.name}/h", read(crystal) / n, h, atol=1e-5, rtol=0.)
        if t != 300.:
            same(evidence, f"{solid.name}/Cp", read(crystal, True) - h * read(amount, True), n * cp, atol=1e-10, rtol=0.)
        if t == T:
            assert read(crystal) / n == pytest.approx((-1216040., -924664.)[i], abs=51.)
        if t == 300.:
            assert read(crystal) / n == pytest.approx((-1213918., -924207.)[i], abs=1.)
    if t != 300.:
        dt = .01
        slope = (read(evaluate(t + dt)[0]) - read(evaluate(t - dt)[0])) / (2 * dt)
        same(evidence, "liquid/Cp", read(liquid, True), slope, atol=0., rtol=1e-6)


@pytest.mark.parametrize("packet", [ZAB, BRU])
def test_outside_shomate(packet: str, evidence: Any) -> None:
    # Isolate the solid lower bound from R2's independent 293.15 K limit.
    solid, _, _ = caloric_solid(packet, False, T, P)
    model = single(packet)
    target = problem(288.15, [solid], {i: .5 * v for i, v in solid.formula.items()})
    state = solve(model, target, evidence, packet)
    item, = actions(model, target, state, [eq.SolvedStateObservable(Kind.SolidEnthalpy, 0)])
    assert item.status == Status.OutsideInterval
