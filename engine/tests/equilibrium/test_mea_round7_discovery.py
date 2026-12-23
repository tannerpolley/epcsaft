"""Fixed-pressure phase discovery at the continued round-7 MEA states in #315."""

import pytest

from epcsaft import _core
from epcsaft.equilibrium import Amounts, Discover, NeutralReference, Phase, Problem, solve_equilibrium
from tests.native_inputs import MEA, nominally_unloaded_mea

# Continued full-support pressure roots in L1, L2, V order. The objective is G/(RT) in mol.
@pytest.mark.application
@pytest.mark.parametrize(
    "temperature,pressure,loading,objective,amounts,densities,compositions",
    [
        (
            313.15, 5968.123548412146, 0.2, -2026.7185000978716,
            (3.4270152444473903, 0.41073069242760185, 5.0920337498807955),
            (39691.38297346604, 47356.601296048335, 2.294013598964956),
            (
                (3.7026618729681305e-11, 0.16978744063471074, 0.8289944200243519, 0.000609330154961099,
                 0.0005991808888097025, 5.346322381073669e-06, 5.210144103640131e-07, 4.1995399395519714e-12,
                 3.76091914910478e-06),
                (9.766032650100553e-11, 1.491668146240062e-154, 1.887260055287109e-05, 0.5180980286018293,
                 0.4445213116474143, 0.001140835356421306, 0.03621866881854644, 1.8694583373317252e-06,
                 4.1341923809810764e-07),
                (6.380927721817127e-07, 0.0036560949138872254, 0.9963432669933406, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            ),
        ),
        (
            373.15, 89002.96264362277, 0.3, -1695.657658264559,
            (3.459339303074517, 0.5918856557206323, 4.879366517226795),
            (42336.863081773554, 43691.08334181212, 28.862843032948202),
            (
                (7.21502058520915e-08, 0.11057611735203415, 0.8855084573104642, 0.0019580224436639695,
                 0.0019065960645093991, 4.6970195670322765e-05, 6.91956154277662e-07, 1.280611487937784e-10,
                 3.0723992368021413e-06),
                (2.46384254005728e-07, 1.4916681462400622e-154, 0.00020275455004660004, 0.5057286144024368,
                 0.4715924206436282, 0.01077880499241691, 0.011684537152723586, 1.2153706774802052e-05,
                 4.681677193018295e-07),
                (0.00016695675491218466, 0.005256494423539404, 0.9945765488215483, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            ),
        ),
    ],
)
def test_round7_discovery_reproduces_continued_liquids_and_vapor(
    temperature: float,
    pressure: float,
    loading: float,
    objective: float,
    amounts: tuple[float, ...],
    densities: tuple[float, ...],
    compositions: tuple[tuple[float, ...], ...],
) -> None:
    model, reactions, _, _, _ = nominally_unloaded_mea(False)
    reference = NeutralReference(
        solvent="water", standard_molality_mol_per_kg=1.0,
        solute_molality_ratios=dict(zip(MEA[:2] + MEA[3:], (1, 1, 5, 2, 1, 1, 1, 1), strict=True)),
    )
    result = solve_equilibrium(model, Problem(
        T=temperature, P=pressure,
        feed=Amounts(dict(zip(MEA[:3], (loading, 1.0, 7.929776437398854), strict=True))),
        phases=Discover(trials=(Phase("L", kind="liquid", support=MEA), Phase("V", kind="vapor", support=MEA[:3]))),
        reactions=reactions, neutral_reference=reference,
    ))
    assert result.success and result.requested_tolerance_met, result.message
    discovery = result.discovery
    assert discovery is not None and discovery.declaration is not None and result.phase_count == 3
    phases = discovery.declaration.phases
    order = sorted(range(3), key=lambda i: (phases[i].kind != _core.PhaseKind.Liquid, result.molar_densities[i]))
    assert [phases[i].kind for i in order] == [_core.PhaseKind.Liquid, _core.PhaseKind.Liquid, _core.PhaseKind.Vapor]
    assert phases[order[-1]].support == [0, 1, 2]
    for actual, expected in (
        ([result.objective], [objective]),
        ([result.amounts[i] for i in order], amounts),
        ([result.molar_densities[i] for i in order], densities),
        ([x for i in order for x in result.phase_mole_fractions(i)], [x for phase in compositions for x in phase]),
    ):
        scale = max(map(abs, (*actual, *expected)))
        assert actual == pytest.approx(expected, abs=1e-10 * scale, rel=0.0)

    # The selected addition passes the production anchoring check for both liquids.
    assert any(
        all(f"addition_{phases[i].name}_root_residual" in trial.quantities for i in order[:2])
        and "addition_gibbs_estimate_over_rt_mol" in trial.quantities
        for report in discovery.rounds for trial in report.trials
    )
