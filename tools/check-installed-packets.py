"""Qualify the reviewed data and explicit native solves in an Engine installation."""

import json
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


def check_polar(root):
    # teqp DD and Clapeyron QQ values at fixed T (K) and molar density (mol/m^3).
    for packet, name, temperature, density, expected, tolerance in (
        ("feos-gross-vrabec-2006/1", "acetone", 300.0, 13300.0, -1.0058669706645276, 1e-12),
        ("feos-gross-2005/1", "carbon dioxide", 250.0, 22000.0, -0.8865873419161613, 1e-10),
        ("feos-gross-2005/1", "benzene", 400.0, 9000.0, -0.12881001685751126, 1e-10),
    ):
        polar = epcsaft.Pure(epcsaft.Parameters.from_packets(root, [(packet, [name])]))
        document = json.loads((root / packet / "parameters/parameters.json").read_bytes())
        document["model_families"] = [f for f in document["model_families"] if f["kind"] != "polar"]
        for component in document["components"]:
            component["coefficients"] = [
                c for c in component["coefficients"] if c["family"] not in
                ("dipole_moment", "dipole_count", "quadrupole_moment", "quadrupole_count")
            ]
        nonpolar = epcsaft.Pure(epcsaft.Parameters.from_mapping(document, components=[name]))
        contribution = (polar.state(temperature, rho=density).residual_helmholtz
                        - nonpolar.state(temperature, rho=density).residual_helmholtz)
        print(f"{name}: polar residual Helmholtz={contribution}, difference={contribution - expected:.3g}")
        assert isclose(contribution, expected, rel_tol=tolerance)


def check_solids(root):
    for packet, name, expected in (
        ("phreeqc-halite/1", "halite", 3.641780362351270),
        ("phreeqc-sylvite/1", "sylvite", 2.075427101925861),
        ("iapws-2009-ice-ih/1", "ice-ih", 0.0),
    ):
        document = json.loads((root / packet / "parameters/parameters.json").read_bytes())
        assert (document["schema"], document["schema_version"]) == ("pure-solid-caloric-records", 2)
        record, = document["solids"]
        assert record["solid_id"] == name
        source = record["dissolution"]
        assert source["form"] == "reaction_constant_ln_polynomial"
        if name == "ice-ih":
            assert record["formula"] == {"water": 1}
            assert source["source_basis"] == "pure-liquid-mole-fraction"
            basis = eq.ReferenceSourceBasis.RawMoleFractionInfiniteDilution
        else:
            assert source["source_basis"] == "molality-infinite-dilution"
            assert source["T_ref_K"] == 298.15
            basis = eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution
        lower, upper = source["valid_K"]
        p_min, p_max = source.get("valid_Pa", (None, None))
        law = eq.ReactionLogPolynomial(**source["coefficients"], reference_temperature=source["T_ref_K"],
                                       temperature_min=lower, temperature_max=upper,
                                       standard_state_id=source["source_basis"])
        solid = eq.Solid(name, formula=record["formula"], correlation=law,
                         reference=eq.ReactionReference(basis, source["reference_pressure_Pa"]),
                         molar_volume_m3_per_mol=record["molar_volume_m3_per_mol"],
                         pressure_min_pa=p_min, pressure_max_pa=p_max)
        t = law.reference_temperature
        ln_k = law.a + law.b / t + law.d * t + law.e / t**2 + law.f * t**2
        print(f"{solid.name} at {t} K: ln K={ln_k}")
        assert isclose(ln_k, expected, rel_tol=1e-12, abs_tol=1e-12 if name == "ice-ih" else 0.0)


def check_installed():
    root = epcsaft.installed_packet_root()
    verify_staged(root.parent)
    matches = epcsaft.find_packets("CCO")
    assert [(row.packet, row.component_id, row.loadable) for row in matches] == [
        ("feos-gross-sadowski-2002/1", "ethanol", True),
        ("feos-gross-sadowski-2002-binary/1", "ethanol", True),
    ], matches.message
    for query, expected in (
        ("C=C", {("feos-gross-sadowski-2001/1", "ethylene"), ("feos-gross-2005/1", "ethylene")}),
        ("Cl", {("feos-gross-vrabec-2006/1", "hcl")}),
        ("acetylene", {("feos-gross-2005/1", "acetylene")}),
        ("C#C", {("feos-gross-2005/1", "acetylene")}),
    ):
        assert {(r.packet, r.component_id) for r in epcsaft.find_packets(query)} == expected, query
    calorics = epcsaft.ThermochemistryPacket(root / "nasa-glenn-2002-ideal-gas/2/parameters/nasa9-records.json")
    assert len(calorics.species_ids) == 1269
    check_polar(root)
    check_solids(root)
    check_pure(root)
    check_binary(root)


if __name__ == "__main__":
    check_installed()
