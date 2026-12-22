"""Issue 664. Liquid chloride molalities in mol/kg water at 298.15 K and 1 bar."""

from collections.abc import Iterator
from math import fsum, isfinite, log10

import numpy as np
import pytest

from epcsaft import Mixture, Parameters, _core, regression
from tests.packets import PACKETS, parameters_json

W, CL = "water", "chloride-anion"
LI, MG, NA, CA, K, H = (name + "-cation" for name in
                        ("lithium", "magnesium", "sodium", "calcium", "potassium", "hydronium"))
T, P = 298.15, 1e5
PACKET = "figiel-2025-chloride-mixture-refit"


@pytest.fixture(scope="module")
def v5() -> Mixture:
    return Mixture(Parameters.from_json(parameters_json(PACKET, 5)))


@pytest.fixture(scope="module")
def v4() -> Mixture:
    return Mixture(Parameters.from_json(parameters_json(PACKET, 4)))


def charge(ion: str) -> int:
    return 2 if ion in (MG, CA) else 1


def ions(m: dict[str, float]) -> dict[str, float]:
    return {**m, CL: fsum(charge(i) * b for i, b in m.items())}


def composition(p: Parameters, m: dict[str, float]) -> list[float]:
    amounts = {W: 1 / p.molar_masses[0], **ions(m)}
    total = fsum(amounts.values())
    return [amounts.get(i, 0.) / total for i in p.component_ids]


def properties(model: Mixture, m: dict[str, float]) -> list[float]:
    names = model.component_ids
    solvent = [float(i == W) for i in names]
    solutes = ions(m)
    vector = [solutes.get(i, 0.) for i in names]
    water = model.reference(T, P, solvent_fractions=solvent).solvent_activity(x=composition(model.parameters, m))
    assert isinstance(water.osmotic_coefficient, float) and water.solvent_activity is not None
    values = [water.osmotic_coefficient, water.solvent_activity, water.state.molar_density]
    for i in m:
        ref = model.reference(T, P, solvent_fractions=solvent, ions=(i, CL), stoichiometry=(1, charge(i)))
        values.append(ref.activity(m[i], solute_molalities=vector).mean_ionic_molality_scale)
    return values


@pytest.mark.parametrize("ion,molality,gamma", [
    (LI, 12., 16.4), (LI, 15., 30.9),  # Hamer–Wu 1972, Table 9
    (MG, 4.75, 11.3582), (MG, 5., 14.3960),  # Goldberg–Nuttall 1978, Table 17
    (H, 12., 17.32), (H, 15., 34.),  # Hamer–Wu HCl, comparison rows 34 and 37
])
def test_binary_activity(v4: Mixture, v5: Mixture, ion: str, molality: float, gamma: float) -> None:
    assert abs(log10(properties(v5, {ion: molality})[-1] / gamma)) <= 0.15
    if ion == LI and molality == 15:
        assert abs(log10(properties(v4, {LI: 15.})[-1] / gamma)) > 0.15


def test_azougen_2010_table_5_row_34(v5: Mixture) -> None:
    # Highest independent LiCl–MgCl2 point, I = 11.25. Compare the printed phi.
    assert abs(log10(properties(v5, {LI: 9., MG: .75})[0] / 2.123)) <= .15


@pytest.mark.parametrize("m", [{NA: 1., MG: 2., CA: .4, K: .1}, {H: .5, NA: 1., MG: .5, CA: .3, K: .2}])
def test_li_free_parity(v4: Mixture, v5: Mixture, m: dict[str, float]) -> None:
    assert properties(v5, m) == pytest.approx(properties(v4, m), rel=1e-10, abs=1e-12)


@pytest.mark.parametrize("partner,limit", [(CA, 8.3), (K, 4.5), (H, 7.)])
def test_stage_two_preservation(v4: Mixture, v5: Mixture, partner: str, limit: float) -> None:
    # Synthetic version 4 targets. The H–Li minimax covers both gammas only.
    strengths = [.5, 1., 2., 3., 4., 5., 6., 7.] if partner == H else [limit * f for f in (.25, .5, .75, 1.)]
    shares = [.005, .05, *(i / 10 for i in range(1, 10)), .95] if partner == H else [.005, .02, .1, .25, .5, .75, .9, .95]
    for strength in strengths:
        for share in shares:
            m = {LI: strength * share, partner: strength * (1 - share) / (3 if partner == CA else 1)}
            old, new = properties(v4, m), properties(v5, m)
            for i in ([3, 4] if partner == H else [0, 3, 4]):
                assert abs(log10(new[i] / old[i])) <= .01, (m, i)


def high_strength_states(s: float) -> Iterator[dict[str, float]]:
    for ion in (LI, H, MG):
        yield {ion: s / (3 if ion == MG else 1)}
    for f in (.25, .5, .75):
        yield {LI: f * s, MG: (1 - f) * s / 3}
    for f in (.1, .25):
        yield {H: f * s, LI: (1 - f) * s}
        yield {H: f * s, MG: (1 - f) * s / 3}
    for na in (.1, .5):
        remaining = s - na
        yield {NA: na, LI: remaining}
        yield {NA: na, MG: remaining / 3}
        yield {NA: na, H: .1 * remaining, LI: .45 * remaining, MG: .15 * remaining}


@pytest.mark.parametrize("strength", [12., 13., 14., 15.])
def test_liquid_health_and_fit_derivatives(v5: Mixture, strength: float) -> None:
    """A4 numerical checks only. Halite-supersaturated states are metastable."""
    p = v5.parameters
    chart = regression.CoordinateSet()
    chart.coordinates = [
        regression.coordinate(p, [("segment_diameter", LI, 1.), ("packing_diameter", LI, .88)], origin=0, scale=1),
        regression.coordinate(p, [("debye_huckel_diameter", LI, 1.)], origin=0, scale=10),
        regression.coordinate(p, [("k_ij", (LI, W), 1.)], origin=0, scale=1),
        regression.coordinate(p, [("k_ij", (LI, CL), 1.)], origin=0, scale=10),
        *(regression.coordinate(p, [(family, pair, 1.)], origin=0, scale=scale)
          for pair in [(LI, MG), (LI, NA), (LI, CA), (LI, K), (H, LI)]
          for family, scale in [("cation_pair_mixing", .1), ("cation_triple_mixing", .01)]),
    ]
    start = chart.start(p._native)
    active = Mixture(p, active_parameters=chart.active())
    ref = active.reference(T, P, solvent_fractions=[float(i == W) for i in p.component_ids])
    for m in high_strength_states(strength):
        x = composition(p, m)
        water = ref.solvent_activity(x=x)
        state = water.state
        closure = state.density_pressure_closure
        assert closure is not None and closure.requested_tolerance_met
        assert state.returned_density_branch == _core.DensityBranch.Liquid
        assert state.pressure_density_derivative > 0
        assert water.solvent_activity is not None and 0 < water.solvent_activity < 1
        rows = [regression.mixture_osmotic_coefficient(p, T, P, dict(zip(p.component_ids, x)), observed=1, scale=1)]
        rows.extend(regression.electrolyte(
            p, "mean_ionic_activity_coefficient", T, P, {W: 1}, ions=(i, CL), stoichiometry=(1, charge(i)),
            molality=m[i], solute_molalities=ions(m), observed=1, form="log_ratio",
        ) for i in m)
        result = regression.differentiate(p, chart, rows, optimizer=start)
        assert len(result.predictions) == len(rows) and all(isfinite(y) and y > 0 for y in result.predictions)
        jac = np.array(result.optimizer_gradient).reshape(len(rows), len(start))
        mapping = np.array(result.chart.map).reshape(-1, len(start))
        aw = np.asarray(water.solvent_activity_parameter_derivative, dtype=float) @ mapping
        exact = np.vstack([jac, aw])
        assert np.isfinite(exact).all()
        if m == {LI: 7.5, MG: 2.5}:
            # Equal I shares. Perturb the six applicable optimizer coordinates by
            # 1e-5 (physical step = 1e-5 times each declared scale).
            for j in range(6):
                values = []
                for step in (-1e-5, 1e-5):
                    point = start.copy()
                    point[j] += step
                    native = regression.evaluate_coordinates(p, chart, point, []).parameters
                    phi, activity, _, *gammas = properties(Mixture(Parameters(native, p.component_ids, p.site_ids)), m)
                    values.append(np.array([phi, *gammas, activity]))
                np.testing.assert_allclose(exact[:, j], (values[1] - values[0]) / 2e-5, rtol=1e-6, atol=0)


BRINE = "issue-575-na-k-ca-brine-298-15-k"


@pytest.mark.parametrize("m,expected", [
    ({LI: 7.499, MG: 2.5}, set()),
    ({LI: 7.501, MG: 2.5}, {"issue-664-li-mg-298-15-k"}),
    ({K: .901, MG: 3.}, {BRINE}),
    ({NA: .901, MG: 3.}, {BRINE}),
    ({CA: 3.301}, {BRINE}),
    ({H: 7.001}, {"hydrogen-chloride-298-15-k"}),
])
def test_ionic_strength_domains(v5: Mixture, m: dict[str, float], expected: set[str]) -> None:
    model = Mixture(Parameters.from_packets(PACKETS, [(f"{PACKET}/5", v5.component_ids)]))
    violations = model.outside_domains(composition(model.parameters, m), T=T, P=P)
    assert {v.domain_id for v in violations} == expected
    assert all(v.variable == "ionic_strength" and v.side == "above" for v in violations)
