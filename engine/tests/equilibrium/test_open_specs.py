"""F10. Manufactured molal reference, closed inventory and open inverse."""
from __future__ import annotations

from dataclasses import replace
import json
import math
from typing import Any

import numpy as np
import pytest

from epcsaft import Mixture, ParameterError, Parameters, equilibrium as eq, regression
from tests.native_inputs import parameters

D = eq.SolvedStateActionDirection
Observable = eq.SolvedStateObservable
K = eq.SolvedStateObservableKind
W, H, A, B = "water", "H+", "A-", "B"
REFERENCE = eq.ReactionReference(eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution, 5e6)


def electrolyte(charges: tuple[int, ...] = (0, 1, -1, 0), *, asymmetric: bool = False,
                kij: float = .03, mass: float = 18.) -> Mixture:
    """Same synthetic electrolyte as the Rust open and compartment falsifiers."""
    ids = (W, H, A, B, "HA")[:len(charges)]
    components, pairs = [], []
    for i, (name, z) in enumerate(zip(ids, charges, strict=True)):
        fixed = {"charge_number": {"value": dict(magnitude=z, unit="elementary-charge")}}
        sigma = (3.1, 2.4, 4.2, 3.1)[i] if asymmetric else 3.1
        fields = [("segment_count", 1.5, "dimensionless"), ("segment_diameter", sigma, "angstrom"),
                  ("dispersion_energy_over_k", 320. if i == 3 else 340., "kelvin")]
        if z:
            fields.extend([("packing_diameter", 2.6, "angstrom"), ("debye_huckel_diameter", 2.7, "angstrom"),
                           ("ion_specific_suppression_coefficient", 1.7, "dimensionless")])
        else:
            fixed["molar_mass"] = {"value": dict(magnitude=mass if i == 0 else 18., unit="gram / mole")}
            fields.append(("relative_permittivity", 78., "dimensionless"))
        components.append(dict(component_id=name, fixed=fixed, coefficients=[
            dict(identity=f"component/{name}/{key}", family=key, value=dict(magnitude=v, unit=unit))
            for key, v, unit in fields]))
        for other in ids[:i]:
            pairs.append(dict(component_id_a=name, component_id_b=other, coefficients=[
                dict(identity=f"pair/{name}/{other}/k_ij", family="k_ij",
                     value=dict(magnitude=kij if i == 1 else 0., unit="dimensionless"))]))
    p = Parameters.from_mapping(dict(schema="epcsaft.parameters", schema_version=1, components=components,
        pairs=pairs, model_families=[dict(kind="base", choice="pc-saft"), dict(kind="association", choice="none"),
                                    dict(kind="electrolyte", choice="fully-dissociated-debye-huckel", ionic_dispersion="all-ion-pairs"),
                                    dict(kind="permittivity", choice="ion-specific-suppression")]))
    return Mixture(p, active_parameters=[regression.active_parameter(p, "k_ij", (H, W))])


def solve(m: Mixture, p: eq.Problem) -> eq.EquilibriumResult:
    r = eq.solve_equilibrium(m, p)
    assert r.success and r.requested_tolerance_met, r.message
    return r


def close(a: Any, b: Any) -> None:
    assert np.all(np.isfinite(a)) and np.all(np.isfinite(b))
    assert np.asarray(a) == pytest.approx(np.asarray(b), rel=1e-10, abs=1e-12)


def half(k: float = 10.) -> eq.HalfReaction:
    return eq.HalfReaction({H: -1., B: 1.}, -1., standard_state_id="test-molal", solvent=W,
                           electrode_reference="SHE", equilibrium_constant=k, reference=REFERENCE)


def target(c: eq.OpenCondition, value: float) -> eq.OpenCondition:
    key = "pa" if isinstance(c, (eq.Fugacity, eq.PartialPressure)) else "value"
    if isinstance(c, eq.Redox):
        key = "pe" if c.pe is not None else "eh_v"
    kwargs: dict[str, Any] = {key: value}
    return replace(c, **kwargs)


def open_case(m: Mixture, c: eq.OpenCondition) -> tuple[eq.Problem, eq.EquilibriumResult]:
    gas = isinstance(c, eq.PartialPressure)
    phase = eq.Phase("L", kind="vapor" if gas else "liquid", support=m.component_ids)
    base = {W: 1., H: .2} if gas else {W: 1., H: .02, A: .02, B: .1}
    direction = {H: 1.} if gas else {H: 1., A: 1.}
    p = eq.Problem(T=280., P=1e5 if gas else 5e6, phases=[phase], feed=eq.Amounts(base))
    closed = solve(m, replace(p, feed=eq.Amounts(base | ({H: .24} if gas else {H: .06, A: .06}))))
    actual = eq.condition(m, closed, c).actual
    return replace(p, titrants=[eq.Titrant("dose", direction, 0., .2, .03, target(c, actual))]), closed


def inverse(m: Mixture, p: eq.Problem, closed: eq.EquilibriumResult, extents: list[float]) -> eq.EquilibriumResult:
    c = eq.compile_problem(m, p)
    s = closed.condition_response(c, extents)
    r = solve(m, p)
    assert r.titrant_names == [t.name for t in p.titrants] and s.rank == len(extents)
    close(r.titrant_amounts_mol, extents)
    close(r.solved_feed_mol, closed.solved_feed_mol)
    close(r.amounts, closed.amounts)
    close(r.mole_fractions, closed.mole_fractions)
    close(r.condition_values, [eq.condition(m, closed, t.condition).actual for t in p.titrants])
    close(r.condition_residuals, np.zeros(len(extents)))
    response = [[eq.derivative(m, r, ("TitrantAmount", i), ("condition_targets", j)).action
                 for j in r.titrant_names] for i in r.titrant_names]
    close(np.array(response) @ s.matrix, np.eye(len(extents)))
    return r


@pytest.mark.parametrize("descriptor", [
    eq.Fugacity("L", H, 1e5), eq.PartialPressure("L", H, 1e4), eq.WaterActivity("L", W, 1.),
    eq.PH("L", H, W, 5.), eq.Redox("L", half(), pe=1.), eq.Redox("L", half(), eh_v=.1),
    eq.LoadingRatio("L", {H: 1.}, {W: 1.}, .1),
])
def test_closed_to_open(descriptor: eq.OpenCondition) -> None:
    if isinstance(descriptor, eq.PartialPressure):
        params = parameters([(18., 1., 3.7039, 150.03), (18., 1.6069, 3.5206, 191.42)], [("k_ij", (1, 0), 0.)])
        m = Mixture(Parameters(params._native, (W, H), ()))
    else:
        m = electrolyte()
    p, closed = open_case(m, descriptor)
    r = inverse(m, p, closed, [.04])
    value = eq.derivative(m, r, ("ConditionValue", "dose"), ("condition_targets", "dose"))
    close(value.action, 1.)
    assert r.declaration is not None
    close(eq.solve_equilibrium(m, r.declaration).titrant_amounts_mol, [.04])
    if isinstance(descriptor, eq.PH):
        trial = r.declaration.phases[0]
        trial.composition_guess = [.7, .1, .1, .1]
        options = eq.StabilityOptions()
        options.evaluate_supplied_trials, options.trials = True, [trial]
        assert closed.declaration is not None
        frozen = eq.stability_test(eq.compile_problem(m, p), r, options)
        reference = eq.stability_test(eq.compile_problem(m, closed.declaration), closed, options)
        assert frozen.completed and reference.completed
        close(frozen.plane_over_rt, reference.plane_over_rt)
    if isinstance(descriptor, eq.PartialPressure):
        close(value.value, 1e5 * .24 / 1.24)
    if isinstance(descriptor, eq.Redox) and descriptor.pe is not None:
        log_law = eq.ReactionLogPolynomial(math.log(10.), 0., 0., 0., 280., 270., 300., "test-molal")
        law = replace(half(), equilibrium_constant=None, correlation=log_law)
        close(eq.condition(m, r, eq.Redox("L", law, pe=1.)).actual, r.condition_values[0])
        reverse = replace(half(), stoichiometry={H: 1., B: -1.}, nu_e=1.)
        close(eq.condition(m, r, eq.Redox("L", reverse, pe=1.)).actual - r.condition_values[0], -2.)
        reverse = replace(reverse, equilibrium_constant=.1)
        close(eq.condition(m, r, eq.Redox("L", reverse, pe=1.)).actual, r.condition_values[0])


def test_mapping_snapshot_and_refusals() -> None:
    m = electrolyte()
    p, _ = open_case(m, eq.Redox("L", half(), pe=0.))
    redox = p.titrants[0].condition
    assert isinstance(redox, eq.Redox)
    mapped = eq.problem_from_mapping(dict(T=280., P=5e6, phases=[dict(name="L", kind="liquid", support=m.component_ids)],
        feed=dict(basis="amounts", values={W: 1., H: .02, A: .02, B: .1}),
        titrants=[dict(name="dose", direction={A: 1., H: 1.}, lower_mol=0., upper_mol=.2, seed_mol=.03,
            condition=dict(kind="redox", phase="L", pe=redox.pe, half_reaction=dict(stoichiometry={H: -1., B: 1.},
                nu_e=-1., equilibrium_constant=10., solvent=W, electrode_reference="SHE", standard_state_id="test-molal",
                reference=dict(source_basis="CommonMolalityInfiniteDilution", reference_pressure_pa=5e6))))]))
    [r] = eq.solve_equilibrium_starts(m, mapped, [eq.EquilibriumStart()], eq.EquilibriumWorkLimits()).results
    assert r is not None and r.declaration is not None
    close(r.titrant_amounts_mol, [.04])
    t, = r.declaration.titrants
    assert t.direction == [0., 1., 1., 0.] and t.condition.phase == 0
    t.direction.clear()
    assert r.declaration.titrants[0].direction == [0., 1., 1., 0.]
    for pe, eh in [(None, None), (0., 0.)]:
        with pytest.raises(ParameterError, match="exactly one"):
            eq.Redox("L", half(), pe=pe, eh_v=eh)
    with pytest.raises(ParameterError, match="mixed"):
        eq.compile_problem(m, replace(p, phases=[eq.Phase("L", kind="liquid", pressure_offset_pa=1.)]))
    invalid: list[eq.OpenCondition] = [eq.PH("missing", H, W, 5.), eq.PH("L", "bad", W, 5.), eq.PartialPressure("L", H, 1.)]
    invalid.extend([eq.Redox("L", replace(half(), nu_e=1.), pe=0.),
                    eq.Redox("L", replace(half(), standard_state_id=""), pe=0.),
                    eq.LoadingRatio("L", {H: 1.}, {}, .1)])
    for descriptor in invalid:
        with pytest.raises(ParameterError):
            eq.compile_problem(m, replace(p, titrants=[replace(p.titrants[0], condition=descriptor)]))
    with pytest.raises(ValueError):
        eq.derivative(m, r, ("ConditionValue", 1), ("condition_targets", 0))


def test_open_actions() -> None:
    m = electrolyte()
    p, closed = open_case(m, eq.PH("L", H, W, 5.))
    r, c = solve(m, p), eq.compile_problem(m, p)
    o = Observable(K.TitrantAmount, 0)
    # Scale the target increment to one known interior dose, as in F10.
    scale = .04 * closed.condition_response(c, [.04]).matrix[0][0]
    dc, theta = D(0., 0., [], [], condition_targets=[scale]), D(0., 0., [], [.1])
    for d in [dc, theta, D(10., 0., [], []), D(0., 5e7, [], []), D(0., 0., [0., .01, .01, 0.], [])]:
        [check] = eq.solved_state_difference(c, r, [o], d, 1e-5, 1e-6, 10.)
        assert check.status == "passed", check.cause
        close(eq.derivative(m, r, ("TitrantAmount", "dose"), d).action, check.exact)
    mixed = eq.solved_state_actions(c, r, eq.SolvedStateActionRequest([o], [dc, theta])).results[0]
    def first(h: float) -> Any:
        varied = electrolyte(kij=.03 + h * .1)
        return eq.derivative(varied, solve(varied, p), ("TitrantAmount", "dose"), dc).action
    assert mixed.action == pytest.approx((first(1e-5) - first(-1e-5)) / 2e-5, rel=1e-6, abs=0.)


def test_buffer_capacity() -> None:
    m = electrolyte((0, 1, -1, 1, 0), kij=0.)
    acid, total, ka = "HA", .01, 1e-5
    base = eq.Problem(T=298.15, P=5e6, feed=eq.Amounts({W: 1/.018, acid: total}), phases=[eq.Phase("L", kind="liquid")],
        neutral_reference=eq.NeutralReference(solvent=W, solute_molality_ratios={H: 1., A: 2., B: 1., acid: 1.},
                                              standard_molality_mol_per_kg=1.),
        reactions=[eq.Reaction({H: 1., A: 1., acid: -1.}, name="HA", equilibrium_constant=ka, reference=REFERENCE)])
    previous = 0.
    for ph in (4., 5., 6.):
        p = replace(base, titrants=[eq.Titrant("base", {A: 1., B: 1., acid: -1.}, 0., total, .005, eq.PH("L", H, W, ph))])
        r = solve(m, p)
        b, = r.titrant_amounts_mol
        gamma = np.array(eq.reaction_activities(m, r)[0].species.activities, dtype=float) / (r.amounts[0] * np.array(r.mole_fractions))
        h = 10.**-ph
        close(b, total * ka / (ka + h * gamma[2] / gamma[4]) - h / gamma[1])
        closed = solve(m, replace(base, feed=eq.Amounts({W: 1/.018, acid: total-b, A: b, B: b})))
        beta = eq.derivative(m, r, ("TitrantAmount", "base"), ("condition_targets", "base")).action
        assert beta is not None and beta > 0 and b > previous
        close(beta * closed.condition_response(eq.compile_problem(m, p), [b]).matrix[0][0], 1.)
        previous = b


@pytest.mark.parametrize("feed,present", [(1e-4, False), (1e-3, True)])
def test_joint_carbonate_calcite(feed: float, present: bool) -> None:
    from tests.equilibrium import test_calcite as ca
    from tests.equilibrium.pitzer import REFERENCE as calcite_reference
    from tests.native_inputs import HALITE_T as temp
    from tests.packets import parameters_json

    # Native F10 carbonate fixture. Held + MEA v5 ions and molecular CO2,
    # water-only association and manufactured zero missing unlike interactions.
    z = [0, 2, -1, -2, 1, -1, 0, 1]
    held = json.loads(parameters_json("held-2014-strategy2", 2).read_text())
    # Revision 2 stores the water interactions evaluated at its single temperature.
    domain = next(d for d in held["domains"] if d["kind"] == "reported-conditions")
    assert domain["temperature_min"]["magnitude"] == temp == domain["temperature_max"]["magnitude"]
    values = {item["identity"]: float(item["value"]["magnitude"])
              for record in (*held["components"], *held["pairs"]) for item in record["coefficients"]}
    calcium, sodium = (f"component/{ion}" for ion in (ca.CALCIUM, ca.SODIUM))
    sigma = [2.7927, values[f"{calcium}/segment_diameter"], 2.9296, 2.4422, 3.4654, 2.0177, 2.7852,
             values[f"{sodium}/segment_diameter"]]
    water_k = [0., values[f"pair/{ca.CALCIUM}/water/k_ij"], .5, -.25, .25, -.25, -.02424240226792941,
               values[f"pair/{ca.SODIUM}/water/k_ij"]]
    counts = [1.2047, values[f"{calcium}/segment_count"], 1., 1., 1., 1., 2.0729, values[f"{sodium}/segment_count"]]
    energies = [353.95, values[f"{calcium}/dispersion_energy_over_k"], 70., 249.26, 500., 650., 173.44025,
                values[f"{sodium}/dispersion_energy_over_k"]]
    species = [(18.01528 if i == 0 else 44.01, count, sigma[i], eps)
               for i, (count, eps) in enumerate(zip(counts, energies, strict=True))]
    extra: list[tuple[str, tuple[int, ...], float, str]] = [
        ("sigma_term_amplitude", (0, 0), 10.11, "angstrom"), ("sigma_term_exponent", (0, 0), -.01775, "1 / kelvin"),
        ("sigma_term_amplitude", (1, 0), -1.417, "angstrom"), ("sigma_term_exponent", (1, 0), -.01146, "1 / kelvin")]
    for i, charge in enumerate(z):
        if charge:
            extra.extend((f, (i,), .88*sigma[i], "angstrom") for f in ("packing_diameter", "debye_huckel_diameter"))
        else:
            extra.append(("relative_permittivity", (i,), 78.09, "dimensionless"))
    pairs = [("k_ij", (i, j), water_k[i] if j == 0 else 0.) for i in range(8) for j in range(i) if z[i]*z[j] <= 0]
    pairs.extend([("association_energy_over_k", (0, 1), 2425.7), ("association_volume", (0, 1), .0451)])
    pars = parameters(species, pairs, ((0, 0), (1, 1)), z, extra,
                      ("fully-dissociated-debye-huckel", "exclude-same-sign-ion-pairs", "solvent-only"))
    m = Mixture(Parameters(pars._native, (*ca.SPECIES, "CO2", ca.SODIUM), pars.site_ids))
    original = ca.calcite_problem(feed, eq.Free(), 0)
    # Li-bicarbonate R2, common molal infinite dilution, 298.15 K.
    k1 = math.exp(24.109329984336796 - 12092.1/temp - 36.7816*math.log(temp/313.15))
    hydration = eq.Reaction({W: -2., ca.BICARBONATE: 1., ca.HYDRONIUM: 1., "CO2": -1.},
                            equilibrium_constant=k1, reference=calcite_reference, name="hydration")
    base = {W: 1/.01801528, ca.CALCIUM: feed, ca.CARBONATE: feed}
    p = replace(original, reactions=[*original.reactions, hydration], feed=eq.Amounts(base),
        neutral_reference=eq.NeutralReference(solvent=W, solute_molality_ratios=dict(zip(m.component_ids[1:],
            [1., 1., 1., 2., 2., 1., 1.], strict=True)), standard_molality_mol_per_kg=1.))
    closed = solve(m, replace(p, feed=eq.Amounts(base | {ca.SODIUM: 2e-5, ca.HYDROXIDE: 2e-5, "CO2": 4e-5})))
    ph = eq.condition(m, closed, eq.PH("L", ca.HYDRONIUM, W, 7.)).actual
    fugacity = eq.condition(m, closed, eq.Fugacity("L", "CO2", 1e4)).actual
    p = replace(p, titrants=[
        eq.Titrant("NaOH", {ca.HYDROXIDE: 1., ca.SODIUM: 1.}, 0., 1e-4, 3e-5, eq.PH("L", ca.HYDRONIUM, W, ph)),
        eq.Titrant("CO2", {"CO2": 1.}, 0., 1e-4, 3e-5, eq.Fugacity("L", "CO2", fugacity))])
    r = inverse(m, p, closed, [2e-5, 4e-5])
    solid, = r.solid_amounts
    assert (solid > 0.) == present
    n = np.array(r.mole_fractions) * r.amounts[0]
    close([n[1]+solid, n[2]+n[3]+n[6]+solid, n[7], n @ z], [feed, feed+4e-5, 2e-5, 0.])
