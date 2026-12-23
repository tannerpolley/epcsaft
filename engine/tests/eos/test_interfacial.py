"""Planar stationary tension. Thesis Tables A.3, A.6–A.8 use two different SI exponents.

J. Mairhofer, Stuttgart dissertation, chapter 4, pp. 99, 101, 103, 105 and 107.
https://elib.uni-stuttgart.de/server/api/core/bitstreams/fb7f6952-8303-44fc-9d33-5f7541d550ed/content
SHA256 4f2611ec7d18e9271e2a8443a25a8c985f37c2e8e05fb547ec15eae856d74a5f.
Read DGT vector paths linearly between adjacent vertices on the printed axes.
The comparisons use one plotted stroke (9.18 of 4284 vertical drawing units).
These checks concern the published model curves, without experimental uncertainty.
"""
import json
from itertools import combinations
from math import isfinite, sqrt
from typing import Any

import pytest

from epcsaft import ActiveParameter, Mixture, ParameterFamily as F, Parameters, Pure, association_schemes, planar_interface
from epcsaft import equilibrium as eq
from epcsaft.interfacial import InterfaceLimits, PlanarInterface
from tests.eos.test_multipole_mixtures import coefficient
from tests.eos.test_transport import document, row
from tests.equilibrium.test_neutral_phase_boundaries import bubble
from tests.packets import parameters_json


def influence(d: dict[str, Any], ids: tuple[str, ...], values: list[float], beta: float | None) -> Parameters:
    fingerprint = Parameters.from_mapping(d).eos_fingerprint
    form = "geometric" if beta is None else "explicit_pairs"
    d["influence"] = [row(fingerprint, [name], form, c=v) for name, v in zip(ids, values, strict=True)]
    if beta is not None:
        d["influence"].extend(row(fingerprint, [a, b], form, beta=beta) for a, b in combinations(ids, 2))
    return Parameters.from_mapping(d, components=ids)


def check_curve(s: PlanarInterface, ordinate: float, span: float) -> None:
    # All figure ordinates and spans are in mN/m.
    assert abs(1000*s.sigma - ordinate) <= span * 9.18 / 4284


def report(name: str, s: PlanarInterface) -> None:
    d = s.diagnostics
    print(name, "mN/m", 1000*s.sigma, "first", d.first_integral, "mesh", 1000*d.mesh_error,
          "tails", [1000*x for x in d.tail_error], "integrals", d.tensions, "actions", s.actions,
          "residual", d.residual, "lambda", d.multiplier, "refined", d.refinement)
    assert isfinite(s.sigma) and s.sigma > 0
    assert d.bulk_mu_error <= 1e-10 and max(map(abs, d.bulk_energy_error)) <= 1e-10
    assert d.backward_error <= 1e-10 and d.pin_error <= 1e-10
    assert all(a < b for a, b in zip(s.z, s.z[1:]))
    assert s.z[len(s.z)//2] == 0
    assert all(isfinite(r) and r > 0 for v in s.densities for r in v)
    assert abs(d.refinement[-1] - d.refinement[-2]) < abs(d.refinement[-2] - d.refinement[-3])
    if d.rank > 1:
        assert abs(d.tensions[0] - d.tensions[1]) <= 2*d.mesh_error + sum(d.tail_error)
    else:
        # Interleaved first-integral nodes measure pointwise error, whereas
        # the two z integrals are independent piecewise linear estimates.
        assert d.tensions[2] < s.sigma < d.tensions[1]


PURE = [
    ("hexane", (3.0576, 3.7983, 236.77, 86.18), 3.6444985e-19, 300., 22000., None),
    ("methanol", (1.5255, 3.2300, 188.90, 32.04), 2.9493507e-20, 350., 160000., (2899.5, .035176)),
    ("water", (1.0656, 3.0007, 366.51, 18.015), 1.3279471e-20, 350., 42000., (2500.70, .034868)),
]


def saturation(case: int, scale: float = 1., dt: float = 0., de: float = 0.) -> tuple[Pure, eq.EquilibriumResult]:
    name, spec, c, t, p, assoc = PURE[case]
    d = document([spec])
    d["components"][0]["coefficients"][2]["value"]["magnitude"] += de
    if assoc:
        d["model_families"][1]["choice"] = "general-site"
        d["topology"] = association_schemes.scheme("c0", "2B", energy_over_k=assoc[0], volume=assoc[1],
                                                    identity_prefix=name, provenance={"source_id": "thesis"})
    model = Pure(influence(d, ("c0",), [scale*c], None),
                 active_parameters=[ActiveParameter(F.Influence, [0]), ActiveParameter(F.DispersionEnergyOverK, [0])])
    problem = model.saturation(t+dt)
    problem.P = eq.Free(p)
    problem.row_tolerance = 1e-12
    r = eq.solve_equilibrium(model, problem)
    assert r.success, r.message
    return model, r


@pytest.mark.parametrize("case", range(3))
def test_pure(case: int) -> None:
    m, r = saturation(case)
    s = planar_interface(m, r, phases=(0, 1), directions=[eq.SolvedStateActionDirection(0., 0., [0.], [PURE[case][2], 0.])])
    report(PURE[case][0], s)
    # Figs. 4.1a (green), 4.3a (black), 4.5b (blue), all dashed.
    check_curve(s, *[(17.602, 40.), (17.241, 35.), (61.382, 90.)][case])
    assert abs(2*s.actions[0]/s.sigma - 1) <= 1e-10
    reverse = planar_interface(m, r, phases=(1, 0))
    assert [x[0] for x in reverse.densities] == pytest.approx([x[0] for x in s.densities[::-1]], rel=1e-10)
    assert reverse.z == pytest.approx([-z for z in s.z[::-1]], rel=1e-10, abs=1e-22)
    coarse = planar_interface(m, r, phases=(0, 1), limits=InterfaceLimits(refinements=2))
    assert s.diagnostics.first_integral < coarse.diagnostics.first_integral
    assert all(abs(x-s.sigma) < abs(y-s.sigma)
               for x, y in zip(s.diagnostics.tensions, coarse.diagnostics.tensions, strict=True))
    scaled = planar_interface(*saturation(case, 3.), phases=(0, 1), profile=False)
    assert abs(scaled.sigma/s.sigma - sqrt(3.)) <= 1e-10


def test_saturation_actions() -> None:
    directions = [eq.SolvedStateActionDirection(t, 0., [0.], [c, e]) for t, c, e in
                  ((1., 0., 0.), (0., 0., 1.), (0., PURE[0][2], 0.))]
    central = planar_interface(*saturation(0), phases=(0, 1), directions=directions)
    for index, name in enumerate(["dt", "de", "scale"]):
        errors = []
        for h in ([.1, .05, .025] if index != 2 else [.002, .001, .0005]):
            values = [planar_interface(*saturation(0, **{name: float(index == 2)+sign*h}), phases=(0, 1)).sigma
                      for sign in (1, -1)]
            errors.append(abs((values[0]-values[1])/(2*h)/central.actions[index]-1))
        print(name, errors)
        assert errors[-1] < errors[0] and errors[-1] < 1e-6


DECANE = (4.6627, 3.8384, 243.87, 142.29)


def binary(kind: str, x: float, beta: float, *, refinements: int = 3,
           vary_beta: bool = False, reverse: bool = False) -> PlanarInterface:
    if kind == "heptane":
        d = document([(3.4831, 3.8049, 238.40, 100.2), (7.9849, 3.9869, 257.75, 282.55)])
        t, p, c = 343.15, 20000., [4.9391699e-19, 37.5930577e-19]
    else:
        polar = kind == "carbon dioxide"
        d = document([(1.6298, 3.0867, 163.34, 44.01) if polar else (1., 3.7039, 150.03, 16.04), DECANE])
        d["pairs"][0]["coefficients"][0]["value"]["magnitude"] = .0681 if polar else .021
        t, p, c = 323.35 if polar else 310.93, 3e6, [2.7699291e-20 if polar else .1917554e-19, 9.3629705e-19]
        if polar:
            d["model_families"].append(dict(kind="polar", choice="quadrupole-quadrupole"))
            for i, component in enumerate(d["components"]):
                component["coefficients"].extend([
                    coefficient(f"c{i}", "quadrupole_moment", 0. if i else 3.9546, "debye * angstrom"),
                    coefficient(f"c{i}", "quadrupole_count", float(i == 0)),
                ])
    m = Mixture(influence(d, ("c0", "c1"), c, beta), active_parameters=[ActiveParameter(F.InfluenceCorrection, [0])])
    r = eq.solve_equilibrium(m, bubble(m, t, (x, 1-x), p))
    assert r.success, r.message
    print(kind, r.temperature, r.pressure, r.molar_densities)
    directions = [eq.SolvedStateActionDirection(0., 0., [0., 0.], [1.])] if beta or vary_beta else []
    return planar_interface(m, r, phases=("V", "L") if reverse else ("L", "V"), directions=directions,
                            limits=InterfaceLimits(refinements=refinements))


@pytest.mark.parametrize("kind,x,beta,ordinate,span", [
    # Fig. 4.6a, red dashed, at 21.712 and 76.824 bar on the bubble curve.
    ("methane", .1, 0., 18.508, 25.), ("methane", .3, 0., 11.716, 25.),
    # Fig. 4.6b, blue dash-dot and double-dash-dot, liquid x_heptane.
    ("heptane", .5, .1, 20.246, 15.), ("heptane", .5, .5, 18.511, 15.),
    # Fig. 4.9a, blue dashed, 323.35 K at 20.568 bar.
    ("carbon dioxide", .2, 0., 16.308, 25.),
])
def test_binary(kind: str, x: float, beta: float, ordinate: float, span: float) -> None:
    s = binary(kind, x, beta)
    report(f"{kind} {x} {beta}", s)
    check_curve(s, ordinate, span)
    assert s.diagnostics.rank == (2 if beta else 1)


def aqueous(t: float, beta: float, pressure: float = 1e5, derivative: bool = False,
            refinements: int = 3) -> PlanarInterface:
    names: tuple[str, ...]
    feed: tuple[float, ...]
    starts: tuple[tuple[float, ...], ...]
    if t == 293.15:
        names, feed, starts = ("water", "isobutanol"), (.6, .4), ((.999, .001), (.3, .7))
    else:
        names, feed = ("water", "ethanol", "isobutanol"), (.8, .02, .18)
        starts = ((.98, .01, .01), (.5, .03, .47) if t == 364. else (.713829, .039282, .246889))
    doc = json.loads(parameters_json("khudaida-2026-figure-2-electrolyte-lle", 7).read_text())
    m = Mixture(influence(doc, names, [1e-20]*len(names), beta))
    phases = [eq.Phase("first", kind="liquid", composition_guess=starts[0]),
              eq.Phase("second", kind="vapor" if t == 365. else "liquid", composition_guess=starts[1])]
    problem = eq.Problem(T=t, P=pressure, feed=eq.Amounts(dict(zip(names, feed, strict=True))), phases=phases)
    r = eq.solve_equilibrium(m, problem)
    assert r.success, r.message
    directions = [eq.SolvedStateActionDirection(0., 1., [0.]*len(names), [])] if derivative else []
    return planar_interface(m, r, phases=("first", "second"), directions=directions,
                            limits=InterfaceLimits(intervals=256 if t == 365. else 128, refinements=refinements))


@pytest.mark.parametrize("t", [293.15, 364., 365.])
@pytest.mark.parametrize("beta", [1., .5])
def test_aqueous(t: float, beta: float) -> None:
    report(f"aqueous {t} {beta}", aqueous(t, beta))


def test_coupled_orientation_and_rank_change() -> None:
    with pytest.raises(ValueError, match="rank-changing"):
        binary("methane", .1, 0., vary_beta=True)
    forward = binary("heptane", .5, .1)
    reverse = binary("heptane", .5, .1, reverse=True)
    assert forward.sigma == pytest.approx(reverse.sigma, rel=1e-10)
    assert forward.actions == pytest.approx(reverse.actions, rel=1e-10)
    assert forward.z == pytest.approx([-z for z in reversed(reverse.z)], rel=1e-10, abs=1e-22)
    for density, other in zip(forward.densities, reversed(reverse.densities), strict=True):
        assert density == pytest.approx(other, rel=1e-8, abs=1e-9)


def test_pair_and_pressure_actions() -> None:
    for name, point, steps in (("beta", .5, (.02, .01, .005)), ("pressure", 1e5, (20000., 10000., 5000.))):
        def resolve(v: float, refinements: int = 3) -> PlanarInterface:
            if name == "beta":
                return binary("heptane", .5, v, refinements=refinements)
            return aqueous(293.15, .5, v, v == point, refinements)
        s = resolve(point)
        pairs = [(resolve(point+h), resolve(point-h)) for h in steps]
        differences = [(plus.sigma-minus.sigma)/(2*h) for h, (plus, minus) in zip(steps, pairs, strict=True)]
        # The physical decay lengths move with the parameters. The discretization
        # error in the centered comparison therefore changes on both sides.
        plus, minus = pairs[-1]
        coarse = (plus.diagnostics.refinement[-2]-minus.diagnostics.refinement[-2])/(2*steps[-1])
        mesh_change = abs(coarse-differences[-1])
        errors = [abs(v/s.actions[0]-1) for v in differences]
        print(name, "FD relative differences", errors, "mesh action", s.diagnostics.action_error)
        # Compare like meshes. A coarse FD can accidentally agree more closely
        # with a fine action when their discretization errors cancel.
        coarse_action = resolve(point, refinements=2).actions[0]
        assert abs(differences[-1]-s.actions[0]) < abs(coarse-coarse_action)
        assert abs(differences[-1]-s.actions[0]) <= (
            abs(differences[-2]-differences[-1]) + s.diagnostics.action_error[0] + mesh_change
        )


def test_refuse_wrong_endpoint_and_free_pressure_direction() -> None:
    m, r = saturation(0)
    with pytest.raises(ValueError, match="distinct"):
        planar_interface(m, r, phases=(0, 0))
    other, _ = saturation(1)
    with pytest.raises(ValueError, match="different model"):
        planar_interface(other, r, phases=(0, 1))
    with pytest.raises((ValueError, RuntimeError), match="pressure|tangent"):
        planar_interface(m, r, phases=(0, 1), directions=[eq.SolvedStateActionDirection(0., 1., [0.], [0., 0.])])
