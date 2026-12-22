"""Scaling on a one-kg water feed. Liquid parameters beyond 298 K are extrapolations."""

from dataclasses import replace
import json
import math
from typing import Any

import pytest

from epcsaft import (
    GAS_CONSTANT_J_PER_MOL_K as R, IdealCorrelation, IdealInterval, IdealNASA9,
    ParameterError, Parameters, Pure, ThermochemistryPacket, ThermochemistryRecord, equilibrium as eq,
)
from tests.equilibrium.pitzer import LN10
from tests.equilibrium.test_calcite import CALCIUM, CARBONATE, CHLORIDE, HYDROXIDE, SODIUM, WATER
from tests.equilibrium.test_evaporite_solid_packets import SULFATE, source_terms
from tests.equilibrium.test_halite_enthalpy import Kind, Status, actions, read
from tests.equilibrium.test_halite_sylvite import liquid_molalities, solve
from tests.equilibrium.test_lithium_carbonate_solids import mineral
from tests.equilibrium.test_scaling_minerals import (
    BA, MINERALS, SR, candidates, check_balance, held_model, isolated_law, problem,
)
from tests.native_inputs import HALITE_P as P, HALITE_T as T, same, solid_from_packet
from tests.packets import PACKETS, parameters_json

GRID = (288.15, T, 333.15, 363.15)
LAWS = {
    "llnl-portlandite": (-218.86, -.079611, 5335.2, 88.592, 83.314),
    "sit-portlandite": (-8.42703196, 0., 965.122),
    "sit-pirssonite": (-7.231831, 0., -500.346),
    "sit-gaylussite": (-3.981689, 0., -1624.414),
}


@pytest.mark.parametrize("packet", LAWS)
def test_analytical_law(packet: str, evidence: Any) -> None:
    solid = mineral("phreeqc-" + packet)
    formula, volume, *_ = MINERALS[solid.name]
    assert solid.formula == formula and solid.molar_volume_m3_per_mol == volume
    assert solid.reference.reference_pressure_pa == P
    feed = {i: .01*v for i, v in formula.items() if i != WATER}
    model = held_model(feed)
    upper = 373.15 if packet.startswith("llnl") else 363.15
    for t in (273.15, *GRID[:-1], upper):
        value, slope = isolated_law(model, problem(t, [solid], feed), evidence)
        terms, slopes = source_terms({"log10_K_coefficients_A1_through_A6": LAWS[packet]}, t)
        expected = LN10 * math.fsum(slopes)
        same(evidence, f"lnK/{t}", value, LN10 * math.fsum(terms), atol=1e-10, rtol=0.)
        same(evidence, f"slope/{t}", slope, expected, atol=1e-10, rtol=0.)
        same(evidence, f"J/mol/{t}", R*t*t*slope, R*t*t*expected, atol=1e-5, rtol=0.)
    for t in (273., upper + .1):
        with pytest.raises(ParameterError, match="temperature outside reaction correlation"):
            eq.solve_equilibrium(model, problem(t, [solid], feed))


def compare_bias(evidence: Any, label: str, actual: float, reference: float, expected: float) -> None:
    bias = 100 * (actual / reference - 1)
    evidence.compare(label, actual, reference, deviation_pct=bias)
    # Regression on signed model bias rounded to 0.01 percentage point.
    assert bias == pytest.approx(expected, abs=.005)


@pytest.mark.parametrize(("db", "bias"), [
    ("llnl", [-30.45, -34.23, -41.31, -44.09]), ("sit", [-7.10, -13.29, -19.87, -13.70]),
])
def test_retrograde_portlandite(db: str, bias: list[float], evidence: Any) -> None:
    solid = mineral(f"phreeqc-{db}-portlandite")
    feed = {CALCIUM: .05, HYDROXIDE: .1}
    model = held_model(feed)
    previous = math.inf
    # Maben (1883), IUPAC SDS 52 p. 133, mol/kg water.
    for t, measured, expected in zip(GRID, (.0229, .0214, .0157, .0113), bias, strict=True):
        state = check_balance(model, problem(t, [solid], feed), evidence, f"{db}/{t}")
        m = liquid_molalities(state)[1]
        assert state.solid_amounts[0] > 0 and 0 < m < previous
        compare_bias(evidence, f"Maben/{t}", m, measured, expected)
        previous = m


@pytest.mark.parametrize("name", MINERALS)
def test_saturation(name: str, evidence: Any) -> None:
    solid = mineral("phreeqc-" + name)
    ions = {i: v for i, v in solid.formula.items() if i != WATER}
    model = held_model(ions)
    hydration = solid.formula.get(WATER, 0)
    sources = json.loads((PACKETS / f"phreeqc-{name}/1/sources/source-locators.json").read_text())
    db = "phreeqc-phreeqc" if name in ("witherite", "strontianite") else "phreeqc-pitzer"
    row = sources[db]["phases"][name]
    assert solid.correlation is not None
    for t in GRID if solid.correlation.temperature_max > T else (T,):
        scale = MINERALS[name][-1]
        for m in (.1*scale, 1e-4 if name == "barite" else 4*scale):
            feed = {i: v*m for i, v in ions.items()}
            target = problem(t, [solid], feed)
            # check_balance verifies SI < 0 for absence and both 1e-9 KKT bounds for presence.
            state = check_balance(model, target, evidence, f"{name}/{t}/{m}")
            if m < scale:
                assert state.solid_amounts[0] == 0
                continue
            assert state.solid_amounts[0] > 0
            pinned = replace(target, solids=[replace(solid, amount=eq.Pinned(0.))])
            fixed = solve(model, pinned, evidence, f"pinned/{name}/{t}")
            si, = fixed.solid_affinity_decades
            assert fixed.solid_amounts[0] == 0 and si > 0
            # Each double salt contributes one CaCO3 and one Na2CO3 at the same composition.
            anion = next(i for i in ions if i.endswith("-anion"))
            lnq = sum(v * math.log(feed[i]) for i, v in ions.items())
            for cation in (i for i in ions if i != anion):
                counts = (int(ions[cation]), 1 if hydration else int(ions[anion]))
                ref = model.reference(t, P, solvent_fractions=[1.] + [0.]*len(ions),
                                      ions=(cation, anion), stoichiometry=counts)
                activity = ref.activity(m, solute_molalities=[0., *feed.values()])
                lnq += sum(counts) * activity.mean_ionic_log_molality_scale
            if hydration:
                aw = ref.solvent_activity(x=fixed.mole_fractions).solvent_activity
                assert aw is not None
                lnq += hydration * math.log(aw)
            lnk = LN10 * (math.fsum(source_terms(row, t)[0]) if "log10_K_coefficients_A1_through_A6" in row
                          else float(row["log_k"]))
            same(evidence, f"SI/{t}", si, (lnq - lnk) / LN10, atol=1e-9, rtol=0.)


# Reaktoro 2.13.0 ActivityModelPitzer(), 101325 Pa, H2O and only the listed ions.
# Embedded pitzer.dat for sulfates, phreeqc.dat for carbonates (Witherite and
# Strontianite absent in pitzer.dat), sit.dat for softening. No aqueous complexes
# or hydrolysis. Compare free metals in mol/kg remaining water and active phases.
@pytest.mark.parametrize(("anion", "t", "reference", "bias"), [
    (SULFATE, T, [6.681962393308665e-8, 9.870743118322145e-5, .011279375541641585], [-13.82, 4.07, 4.26]),
    (SULFATE, 333.15, [1.4001467616363622e-7, 7.033717272471275e-5, .010285475234277764], [-28.61, -18.82, -19.58]),
    (CARBONATE, T, [3.687027571400346e-5, 7.207912896714277e-6, 4.450110374976472e-5], [-2.23, -2.22, 7.34]),
    (CARBONATE, 333.15, [3.736475514033588e-5, 6.271336205653509e-6, 2.33385857343118e-5], [-5.83, -5.83, 18.94]),
])
def test_brine(anion: str, t: float, reference: list[float], bias: list[float], evidence: Any) -> None:
    if anion == SULFATE:
        solids = [mineral("phreeqc-barite"), mineral("phreeqc-celestite"),
                  solid_from_packet("phreeqc-calcium-sulfates", 1, "gypsum")]
    else:
        solids = [mineral("phreeqc-" + n) for n in ("witherite", "strontianite", "calcite")]
    feed = {BA: .001, SR: .005, CALCIUM: .05, anion: .056}
    state = candidates(feed, solids, t, evidence)
    assert all(n > 0 for n in state.solid_amounts)
    for metal, m, ref, expected in zip((BA, SR, CALCIUM), liquid_molalities(state)[1:4], reference, bias, strict=True):
        compare_bias(evidence, metal, m, ref, expected)


@pytest.mark.parametrize(("t", "salt", "active", "reference", "bias"), [
    (T, .01, "gaylussite", 7.334416640634858e-6, -88.21),
    (T, 3., "gaylussite", 3.649307506058287e-7, -94.05),
    (333.15, .01, "calcite", 6.328234376507001e-6, -95.80),
    (333.15, 3., "pirssonite", 3.597958977126342e-7, -95.17),
])
def test_softening(t: float, salt: float, active: str, reference: float, bias: float, evidence: Any) -> None:
    solids = [mineral("phreeqc-" + n) for n in ("sit-portlandite", "calcite", "sit-pirssonite", "sit-gaylussite")]
    feed = {CALCIUM: .01, HYDROXIDE: .02, CARBONATE: 2., SODIUM: 4. + salt, CHLORIDE: salt}
    state = candidates(feed, solids, t, evidence)
    assert [n > 0 for n in state.solid_amounts] == [s.name == active for s in solids]
    compare_bias(evidence, CALCIUM, liquid_molalities(state)[1], reference, bias)


NASA = {"barite": "BaSO4(a)#1", "witherite": "BaCO3(a)#1", "celestite": "SrSO4(a)#1",
        "strontianite": "SrCO3(a)#1", "portlandite": "Ca(OH)2(cr)#1"}


@pytest.mark.parametrize("name", NASA)
@pytest.mark.parametrize("t", [T, 333.15])
def test_calorics(name: str, t: float, evidence: Any) -> None:
    solid = mineral("phreeqc-" + ("sit-portlandite" if name == "portlandite" else name))
    data = json.loads((PACKETS / "nasa-cea-condensed-thermochemistry/1/parameters/nasa9-condensed-records.json").read_text())
    row = next(r for r in data["condensed_records"] if r["condensed_id"] == NASA[name])["intervals"][0]
    p0, gas = data["standard_pressure_Pa"], data["gas_constant_J_per_mol_K"]
    form = IdealNASA9([v * gas / R for v in row["coefficients"]])
    interval = IdealInterval(row["lower_K"], row["upper_K"], True, False, IdealCorrelation(form, p0))
    solid = replace(solid, calorics=[interval])
    m = 1e-4 if name == "barite" else 4*MINERALS[name][-1]
    feed = {i: m*v for i, v in solid.formula.items()}
    water = ThermochemistryPacket(PACKETS / "nasa-glenn-2002-ideal-gas/2/parameters/nasa9-records.json").select([WATER])
    model = held_model(feed, ThermochemistryRecord(water.standard_pressure, [*water.component_intervals, [], []]))
    obs = [eq.SolvedStateObservable(k, 0) for k in (Kind.SolidEnthalpy, Kind.SolidAmount, Kind.PhaseEnthalpy)]

    def evaluate(temp: float, dt: float = 1.) -> list[Any]:
        target = problem(temp, [solid], feed)
        state = solve(model, target, evidence, f"{name}/H/{temp}")
        direction = eq.SolvedStateActionDirection(dt, 0., [0.]*3, [])
        return actions(model, target, state, obs, direction)

    total, amount, phase = evaluate(t)
    if t == T and name in ("barite", "witherite", "strontianite"):
        assert total.status == Status.OutsideInterval
        return
    if t == row["lower_K"]:
        assert total.status == Status.ThermalBoundary
        total, amount, _ = evaluate(t, 0.)
    a, b, c, d, e, f, g, h, _ = row["coefficients"]
    enthalpy = gas * (-a/t + b*math.log(t) + c*t + d*t**2/2 + e*t**3/3 + f*t**4/4 + g*t**5/5 + h)
    cp = gas * (a/t**2 + b/t + c + d*t + e*t**2 + f*t**3 + g*t**4)
    n = read(amount)
    assert n > 0
    molar = read(total)/n
    same(evidence, "H", molar, enthalpy + solid.molar_volume_m3_per_mol*(P-p0), atol=1e-5, rtol=0.)
    if t == row["lower_K"]:
        # At celestite's closed lower endpoint only the record value is defined.
        # Isolate the native NASA9 evaluator as in the halite caloric benchmark.
        params = Parameters.from_json(parameters_json("hda-pc-saft", 1), components=["toluene"])
        evaluator = Pure(params, thermochemistry=ThermochemistryRecord(p0, [[interval]]))
        value = evaluator.state(t, rho=p0/(R*t)).ideal_isobaric_heat_capacity
        assert value is not None
        same(evidence, "endpoint/Cp", value, cp, atol=1e-8, rtol=0.)
        return
    same(evidence, "Cp", (read(total, True)-molar*read(amount, True))/n, cp, atol=1e-8, rtol=0.)
    dt = .01
    fd = (read(evaluate(t+dt)[2]) - read(evaluate(t-dt)[2])) / (2*dt)
    same(evidence, "phase/dH/dT", read(phase, True), fd, atol=0., rtol=1e-6)
