"""Qualify the reviewed data and explicit native solves in an Engine installation."""

import sys
from dataclasses import replace
from math import isclose, log
from pathlib import Path

import epcsaft
from epcsaft import equilibrium as eq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine" / "tools"))
from stage_bundled_packets import verify_staged

SOLVED = 1e-8


def fugacity_gap(model, result):
    log_f_over_p = []
    for phase, density in enumerate(result.molar_densities):
        fractions = result.phase_mole_fractions(phase)
        coefficients = model.state(result.temperature, rho=density, x=fractions).log_fugacity_coefficient
        log_f_over_p.append([log(x) + phi for x, phi in zip(fractions, coefficients, strict=True)])
    return max(abs(left - right) for left, right in zip(*log_f_over_p, strict=True))


def check_pure(root):
    pure = epcsaft.Pure(epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2002/1", ["ethanol"])]))
    problem = replace(pure.saturation(298.15), P=eq.Free(7972.55), row_tolerance=1e-12)
    state = eq.solve_equilibrium(pure, problem)
    assert state.success and state.requested_tolerance_met, state.message
    liquid, vapor = state.molar_densities
    gap = fugacity_gap(pure, state)
    print(f"Ethanol at 298.15 K: P={state.pressure:.14g} Pa, rho_L={liquid:.14g}, rho_V={vapor:.14g} mol/m^3, "
          f"max |d ln f|={gap:.3g}")
    assert liquid > vapor > 0 and gap <= 1e-10
    # Both gate rows in engine/tests/cases/competitor-cross-check/results/*-neutral-saturation-rows.csv.
    for expected in (
        (7972.550402868304, 16924.6677254796, 3.267210612640386),  # FeOs 0.10.1
        (7972.550405927245, 16924.66772421961, 3.267210613913629),  # Clapeyron 0.6.29
    ):
        assert all(isclose(x, y, rel_tol=SOLVED) for x, y in zip((state.pressure, liquid, vapor), expected, strict=True))


def check_binary(root):
    species = ["benzene", "toluene"]
    parameters = epcsaft.Parameters.from_packets(root, [("feos-gross-sadowski-2001/1", species)],
                                                 k_ij={("benzene", "toluene"): 0.0})
    calorics = epcsaft.ThermochemistryPacket(root / "nasa-glenn-2002-ideal-gas/1/parameters/nasa9-records.json")
    model = epcsaft.Mixture(parameters, thermochemistry=calorics.select(species))
    pressure = 692155.2824229583
    feed = eq.Amounts(dict.fromkeys(species, 1.0))
    tp = eq.solve_equilibrium(model, eq.Problem(T=450.0, P=pressure, feed=feed, phases=eq.Discover()))
    assert tp.success and tp.requested_tolerance_met and tp.declaration is not None, tp.message
    compiled = eq.compile_problem(model, tp.declaration)
    liquid, vapor = epcsaft._core.DensityBranch.Liquid, epcsaft._core.DensityBranch.Vapor
    assert tp.identified_phase_states(compiled) == [liquid, vapor]
    kind = eq.SolvedStateObservableKind
    enthalpy = tp.system_property(compiled, kind.SystemEnthalpy).value
    entropy = tp.system_property(compiled, kind.SystemEntropy).value
    phases = [tp.phase_mole_fractions(i) for i in range(2)]
    balance = [sum(n * x for n, x in zip(tp.amounts, fractions, strict=True)) for fractions in zip(*phases)]
    gap = fugacity_gap(model, tp)
    print(f"Benzene/toluene TP: H={enthalpy:.13g} J, S={entropy:.13g} J/K, amounts={tp.amounts} mol, "
          f"compositions={phases}, max |dn|={max(abs(x - 1.0) for x in balance):.3g} mol, max |d ln f|={gap:.3g}")
    assert all(0.0 < n < 2.0 for n in tp.amounts)
    assert all(isclose(n, 1.0, rel_tol=SOLVED) for n in balance) and gap <= 1e-10
    assert isclose(enthalpy, 133229.806, rel_tol=0.0, abs_tol=0.0005)
    assert isclose(entropy, 587.37520, rel_tol=0.0, abs_tol=0.000005)

    problem = eq.Problem(T=eq.Free(449.0), P=pressure, feed=feed, enthalpy_j=enthalpy,
                         phases=[eq.Phase("L", kind="liquid"), eq.Phase("V", kind="vapor")], row_tolerance=1e-10)
    ph = eq.solve_equilibrium(model, problem)
    assert ph.success and ph.requested_tolerance_met, ph.message
    restored = [ph.phase_mole_fractions(i) for i in range(2)]
    print(f"Benzene/toluene PH: T={ph.temperature:.14g} K, amounts={ph.amounts} mol, "
          f"compositions={restored}, max native row residual={max(map(abs, ph.residuals)):.3g}")
    assert isclose(ph.temperature, tp.temperature, rel_tol=SOLVED)
    for actual, expected in ((ph.amounts, tp.amounts), (ph.molar_densities, tp.molar_densities),
                             *zip(restored, phases, strict=True)):
        assert all(isclose(x, y, rel_tol=SOLVED) for x, y in zip(actual, expected, strict=True))


def check_installed():
    root = epcsaft.installed_packet_root()
    verify_staged(root.parent)
    matches = epcsaft.find_packets("CCO")
    assert [(row.packet, row.component_id, row.loadable) for row in matches] == [
        ("feos-gross-sadowski-2002/1", "ethanol", True),
        ("feos-gross-sadowski-2002-binary/1", "ethanol", True),
    ], matches.message
    check_pure(root)
    check_binary(root)


if __name__ == "__main__":
    check_installed()
