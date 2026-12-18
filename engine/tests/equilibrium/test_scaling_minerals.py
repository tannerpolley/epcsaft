"""PHREEQC scaling minerals on the molality standard, one kg initial water."""

from dataclasses import replace
import json
import math
from typing import Any

import pytest

from epcsaft import Mixture, ParameterError, Parameters, equilibrium as eq
from tests.equilibrium.pitzer import LN10
from tests.equilibrium.test_asl_equilibrium_record import OPTIONS
from tests.equilibrium.test_calcite import CALCIUM, CARBONATE, CHLORIDE, HYDROXIDE, MEA, SODIUM, WATER
from tests.equilibrium.test_evaporite_solid_packets import HELD_2008, SULFATE, source_terms
from tests.equilibrium.test_halite_sylvite import actions, liquid_amounts, solve
from tests.native_inputs import HALITE_P as P, HALITE_T as T, WATER_MOLAR_MASS as MW, same, solid_from_packet
from tests.packets import parameters_json

BA, SR = "barium-cation", "strontium-cation"
# Formula in database order, volume (m³/mol), log10 K at 298.15 and 333.15 K,
# and approximate Reaktoro dissolved formula units per kg water at 298.15 K.
MINERALS = {
    "barite": ({BA: 1, SULFATE: 1}, 52.9e-6, -9.907931, None, 1.24e-5),
    "celestite": ({SR: 1, SULFATE: 1}, 46.4e-6, -6.657945, -6.866031, 5.88e-4),
    "witherite": ({BA: 1, CARBONATE: 1}, 46e-6, -8.561659, -8.672187, 1.1e-4),
    "strontianite": ({SR: 1, CARBONATE: 1}, 39.69e-6, -9.270526, -9.447289, 5.8e-5),
    "portlandite": ({CALCIUM: 1, HYDROXIDE: 2}, 33.06e-6, -5.19, None, 1.93e-2),
    "pirssonite": ({SODIUM: 2, CALCIUM: 1, CARBONATE: 2, WATER: 2}, 0.0001035115705001386, -9.234, None, 0.021),
    "gaylussite": ({CALCIUM: 1, CARBONATE: 2, SODIUM: 2, WATER: 5}, 0.00014892061656364666, -9.421, None, 0.0186),
}


def held_model(ions: dict[str, float], thermal: Any = None) -> Mixture:
    held = json.loads(parameters_json(*HELD_2008).read_text())
    if CARBONATE in ions:
        mea = json.loads(MEA.read_text())
        held["sources"] += mea["sources"]
        held["domains"] += mea["domains"]
        borrowed = {CARBONATE, "bicarbonate-anion", "carbon-dioxide"} & ions.keys()
        for component in mea["components"]:
            if component["component_id"] in borrowed:
                component["coefficients"] = [c for c in component["coefficients"]
                                             if c["family"] not in {"born_diameter", "solvation_factor"}]
                held["components"].append(component)
        for pair in mea["pairs"]:
            ids = {pair["component_id_a"], pair["component_id_b"]}
            if ids <= {WATER, *ions} and ids & borrowed:
                held["pairs"].append(pair)
        held["sources"].append({"source_id": "scaling", "citation": "Engine #616 and #624 missing metal-solute pairs"})
        held["domains"].append({"domain_id": "scaling", "kind": "unknown"})
        for species in sorted(borrowed):
            for ion in ions:
                if not ion.endswith("-cation") or ion == "hydronium-cation":
                    continue
                held["pairs"].append({
                    "component_id_a": ion, "component_id_b": species,
                    "coefficients": [{"family": "k_ij", "identity": f"pair/{ion}/{species}/k_ij",
                                      "value": {"magnitude": 0., "unit": "dimensionless"},
                                      "provenance": {"source_id": "scaling", "domain_id": "scaling",
                                                     "locator": "explicit zero"}}],
                })
    return Mixture(Parameters.from_mapping(held, components=[WATER, *ions]), thermochemistry=thermal)


def problem(t: float, solids: list[eq.Solid], feed: dict[str, float], pressure: float = P) -> eq.Problem:
    ratios = {i: sum(s.formula.get(i, 0) for s in solids) for i in feed}
    if CHLORIDE in feed:
        ratios[CHLORIDE] = 1
        ratios[SODIUM] += 1
    return eq.Problem(
        T=t, P=pressure, phases=[eq.Phase("L", kind="liquid", support=[WATER, *feed])], solids=solids,
        feed=eq.Amounts({WATER: 1 / MW, **feed}),
        neutral_reference=eq.NeutralReference(solvent=WATER, solute_molality_ratios=ratios,
                                              standard_molality_mol_per_kg=1.0),
    )


def isolated_law(model: Mixture, target: eq.Problem, evidence: Any) -> tuple[float, float]:
    solid, = target.solids
    law = solid.correlation
    assert law is not None
    pinned = replace(solid, amount=eq.Pinned(0.))
    unit = eq.ReactionLogPolynomial(0., 0., 0., 0., law.reference_temperature,
                                    law.temperature_min, law.temperature_max, law.standard_state_id)
    request = replace(target, solids=[pinned, replace(pinned, name="unit-K", correlation=unit)])
    state = solve(model, request, evidence, f"{solid.name}/law/{target.T}")
    obs = [eq.SolvedStateObservable(eq.SolvedStateObservableKind.SolidSaturationIndex, i) for i in (0, 1)]
    direction = eq.SolvedStateActionDirection(1., 0., [0.] * len(model.component_ids), [])
    slope, unit_slope = actions(model, request, state, obs, direction)
    si, unit_si = state.solid_affinity_decades
    return LN10 * (unit_si - si), LN10 * (unit_slope - slope)


def check_balance(model: Mixture, target: eq.Problem, evidence: Any, label: str) -> eq.EquilibriumResult:
    state = solve(model, target, evidence, label)
    assert target.feed is not None
    for species, amount in zip(model.component_ids, liquid_amounts(state), strict=True):
        uptake = sum(s.formula.get(species, 0.) * n for s, n in zip(target.solids, state.solid_amounts, strict=True))
        same(evidence, f"{label}/{species}", amount + uptake, target.feed.values[species], atol=1e-10, rtol=0.)
    for n, si in zip(state.solid_amounts, state.solid_affinity_decades, strict=True):
        assert n >= 0 and si <= 1e-9 and abs(n * si) <= 1e-9
        assert abs(si) <= 1e-9 if n else si < 0
    return state


def candidates(feed: dict[str, float], solids: list[eq.Solid], t: float, evidence: Any) -> eq.EquilibriumResult:
    model = held_model(feed)
    target = problem(t, solids, feed)
    state = check_balance(model, target, evidence, f"{solids[0].name}/{t}/{tuple(feed.values())}")
    ids = model.component_ids
    assert target.feed is not None
    matrix = [[target.feed.values[i]] for i in ids]
    record = eq.asl_record(model, target, OPTIONS, [0.] * len(ids), matrix,
                           [1.], 0, 0., candidate_solids=True)
    assert isinstance(record, str) and record.strip()
    return state


@pytest.mark.parametrize("name", MINERALS)
def test_dissolution(name: str, evidence: Any) -> None:
    packet = f"phreeqc-{name}"
    solid = solid_from_packet(packet, 1, name)
    formula, volume, log_k, hot, ref = MINERALS[name]
    assert list(solid.formula.items()) == list(formula.items())
    assert solid.molar_volume_m3_per_mol == volume
    assert solid.reference.reference_pressure_pa == P
    sources = json.loads((parameters_json(packet, 1).parents[1] / "sources/source-locators.json").read_text())
    db = sources["phreeqc-phreeqc" if name in ("witherite", "strontianite") else "phreeqc-pitzer"]
    # Older phreeqc4rkt barite gives -9.843845. Use the pinned analytical expression.
    assert db["revision"].startswith("5c2475c")
    row = db["phases"][name]
    variable = "log10_K_coefficients_A1_through_A6" in row
    bounds = (274.15, 523.15) if name == "barite" else (273.15, 373.15) if variable else (T, T)
    assert solid.correlation is not None
    assert (solid.correlation.temperature_min, solid.correlation.temperature_max) == bounds
    feed = {i: ref * v for i, v in formula.items() if i != WATER}
    model = held_model(feed)
    for t in (288.15, T, 333.15, 368.15) if variable else (T,):
        value, slope = isolated_law(model, problem(t, [solid], feed), evidence)
        terms, slopes = source_terms(row, t) if variable else ((float(row["log_k"]),), (0.,))
        same(evidence, f"{name}/lnK/{t}", value, LN10 * math.fsum(terms), atol=1e-10, rtol=0.)
        same(evidence, f"{name}/slope/{t}", slope, LN10 * math.fsum(slopes), atol=1e-10, rtol=0.)
        if t == T or (t == 333.15 and hot is not None):
            assert value / LN10 == pytest.approx(log_k if t == T else hot, abs=5e-7)
    for t in (bounds[0] - 1, bounds[1] + 1) if variable else (298., 300.):
        with pytest.raises(ParameterError, match="temperature outside reaction correlation"):
            eq.solve_equilibrium(model, problem(t, [solid], feed))


@pytest.mark.parametrize("name", MINERALS)
def test_precipitation(name: str, evidence: Any) -> None:
    solid = solid_from_packet(f"phreeqc-{name}", 1, name)
    ref = MINERALS[name][-1]
    ions = {i: v for i, v in solid.formula.items() if i != WATER}
    model = held_model(ions)
    for factor in (0.1, 1e-4 / ref if name == "barite" else 4.):
        feed = {i: factor * ref * v for i, v in ions.items()}
        state = check_balance(model, problem(T, [solid], feed), evidence, f"{name}/{factor}")
        n, = state.solid_amounts
        if factor < 1:
            assert n == 0
        else:
            assert n > 0
            water, first, *_ = liquid_amounts(state)
            m = first / next(iter(ions.values())) / (water * MW)
            evidence.observe(name, molality=m, reaktoro=ref)
            # Stoichiometric MCO3 dissolution omits bicarbonate hydrolysis and
            # uses zero metal-carbonate k_ij. Compare scales, not total dissolved metal parity.
            if name in ("strontianite", "witherite"):
                assert 1 / 3 < m / ref < 1
            else:
                assert m == pytest.approx(ref, rel=.1)


@pytest.mark.parametrize("t", [T, 333.15])
@pytest.mark.parametrize(("ba", "sr", "ca", "active"), [(1e-4, 1e-5, .001, 1), (.001, .005, .05, 3)])
def test_sulfate_scaling(t: float, ba: float, sr: float, ca: float, active: int, evidence: Any) -> None:
    solids = [solid_from_packet("phreeqc-" + name, 1, name) for name in ("barite", "celestite")]
    solids.append(solid_from_packet("phreeqc-calcium-sulfates", 1, "gypsum"))
    state = candidates({BA: ba, SR: sr, CALCIUM: ca, SULFATE: ba + sr + ca}, solids, t, evidence)
    assert [n > 0 for n in state.solid_amounts] == [True, active == 3, active == 3]


@pytest.mark.parametrize(("salt", "active"), [(.01, "gaylussite"), (3., "pirssonite")])
def test_hydrate_selection(salt: float, active: str, evidence: Any) -> None:
    names = ("portlandite", "calcite", "pirssonite", "gaylussite")
    solids = [solid_from_packet("phreeqc-" + name, 1, name) for name in names]
    feed = {CALCIUM: .01, HYDROXIDE: .02, CARBONATE: 2., SODIUM: 4. + salt, CHLORIDE: salt}
    state = candidates(feed, solids, T, evidence)
    assert [n > 0 for n in state.solid_amounts] == [name == active for name in names]
    # The common ion product cancels, leaving three waters and the log K difference.
    model = held_model(feed)
    x = state.mole_fractions
    liquid = model.state(T, P=P, x=x, phase="liquid").log_fugacity_coefficient
    pure = model.state(T, P=P, x=[1.] + [0.] * len(feed), phase="liquid").log_fugacity_coefficient
    assert liquid is not None and liquid[0] is not None
    assert pure is not None and pure[0] is not None
    log_aw = (math.log(x[0]) + liquid[0] - pure[0]) / LN10
    pir, gay = state.solid_affinity_decades[2:]
    same(evidence, "hydrate/SI-difference", gay - pir, 3 * log_aw + .187, atol=1e-9, rtol=0., salt=salt)
